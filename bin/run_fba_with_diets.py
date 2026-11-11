#!/usr/bin/env python3
"""
Run FBA simulations with AGORA diets on reconstructed genome-scale metabolic models.

Diets specify consumed nutrient rates. Models can still access other exchanges
(water, inorganic ions, oxygen) that are not diet-restricted.
"""

import json
import csv
from pathlib import Path
from datetime import datetime
from cobra.io import read_sbml_model

# Paths
MODELS_DIR = Path("results/models")
DIETS_DIR = Path("data/agora_diets")
OUTPUT_DIR = Path("results/fba_simulations")

# Create output directory structure
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
FLUXES_DIR = OUTPUT_DIR / "flux_distributions"
FLUXES_DIR.mkdir(parents=True, exist_ok=True)

# Load all diets
diets = {}
for diet_file in sorted(DIETS_DIR.glob("*.json")):
    if diet_file.name == "index.json":
        continue
    diet_name = diet_file.stem
    with open(diet_file) as f:
        diet_data = json.load(f)
        diets[diet_name] = diet_data["metabolites"]

print("="*80)
print("FBA SIMULATIONS WITH AGORA DIETS")
print("="*80)
print(f"\nFound {len(diets)} diets and {len(list(MODELS_DIR.glob('*.xml')))} models")
print(f"Output: {OUTPUT_DIR}/\n")

# Summary statistics
summary_rows = []
model_results = {}

# Get all model files
model_files = sorted(MODELS_DIR.glob("*.xml"))
total = len(model_files)

for i, model_path in enumerate(model_files, 1):
    model_id = model_path.stem
    model_results[model_id] = {}
    
    try:
        # Load model
        model = read_sbml_model(str(model_path))
        
        # Find biomass reaction
        biomass_rxns = [r for r in model.reactions if 'biomass' in r.id.lower()]
        if not biomass_rxns:
            print(f"[{i:3d}/{total}] {model_id:25s} ✗ No biomass reaction")
            continue
        
        biomass_rxn = biomass_rxns[0]
        model.objective = biomass_rxn
        
        # Ensure all exchange reactions are open
        for rxn in model.exchanges:
            rxn.lower_bound = -1000.0
            rxn.upper_bound = 1000.0
        
        # Run FBA for each diet
        diet_fluxes = {}
        diet_summary = {}
        
        for diet_name, metabolites in diets.items():
            try:
                # Apply diet upper bounds to limit uptake
                diet_model = model.copy()
                
                for diet_met_id, max_rate in metabolites.items():
                    # Find exchange reaction for this metabolite
                    try:
                        diet_model.metabolites.get_by_id(diet_met_id)
                        # Found it, now find the exchange
                        for rxn in diet_model.exchanges:
                            if diet_met_id in [m.id for m in rxn.metabolites]:
                                # Set uptake constraint
                                rxn.lower_bound = -max_rate
                                break
                    except KeyError:
                        # Metabolite not in this model
                        pass
                
                # Run FBA
                solution = diet_model.optimize()
                
                if solution.status == "optimal" and solution.objective_value is not None:
                    growth_rate = solution.objective_value
                    
                    # Store flux distribution
                    flux_dict = {rxn.id: float(solution.fluxes[rxn.id]) for rxn in diet_model.reactions}
                    diet_fluxes[diet_name] = {
                        "growth_rate": float(growth_rate),
                        "status": solution.status,
                        "fluxes": flux_dict
                    }
                    
                    diet_summary[diet_name] = {
                        "growth_rate": float(growth_rate),
                        "active_reactions": sum(1 for v in flux_dict.values() if abs(v) > 1e-6),
                        "status": solution.status
                    }
                else:
                    diet_summary[diet_name] = {
                        "growth_rate": None,
                        "active_reactions": 0,
                        "status": solution.status if solution else "no_solution"
                    }
                    
            except Exception as e:
                diet_summary[diet_name] = {
                    "growth_rate": None,
                    "active_reactions": 0,
                    "status": "error",
                    "error": str(e)[:30]
                }
        
        # Save flux distribution for this model
        flux_file = FLUXES_DIR / f"{model_id}_fluxes.json"
        with open(flux_file, 'w') as f:
            json.dump(diet_fluxes, f)
        
        model_results[model_id] = diet_summary
        
        # Find best diet
        growable_diets = [(d, v) for d, v in diet_summary.items() if v.get("growth_rate") and v["growth_rate"] > 1e-6]
        if growable_diets:
            best_diet, best_result = max(growable_diets, key=lambda x: x[1]["growth_rate"])
            best_growth = best_result["growth_rate"]
            status_str = "✓"
            print(f"[{i:3d}/{total}] {model_id:25s} {status_str} Best: {best_diet:30s} gr={best_growth:.4f}")
        else:
            print(f"[{i:3d}/{total}] {model_id:25s} ⚠ No growth on any diet")
        
        # Add to summary
        for diet_name, results in diet_summary.items():
            summary_rows.append({
                "model_id": model_id,
                "diet": diet_name,
                "growth_rate": results.get("growth_rate"),
                "active_reactions": results.get("active_reactions"),
                "status": results.get("status")
            })
        
    except Exception as e:
        print(f"[{i:3d}/{total}] {model_id:25s} ERROR: {str(e)[:40]}")

# Save summary CSV
summary_file = OUTPUT_DIR / "fba_summary.csv"
if summary_rows:
    with open(summary_file, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=summary_rows[0].keys())
        writer.writeheader()
        writer.writerows(summary_rows)

# Save detailed results JSON
results_file = OUTPUT_DIR / "fba_results.json"
with open(results_file, 'w') as f:
    json.dump({
        "metadata": {
            "timestamp": datetime.now().isoformat(),
            "models": len(model_files),
            "diets": len(diets),
            "diet_names": list(diets.keys())
        },
        "results": model_results
    }, f, indent=2)

# Print summary statistics
print(f"\n" + "="*80)
print("SUMMARY STATISTICS")
print("="*80)

# Calculate growth statistics per diet
diet_stats = {}
for row in summary_rows:
    diet = row["diet"]
    if diet not in diet_stats:
        diet_stats[diet] = {"count": 0, "growth_sum": 0, "can_grow": 0}
    
    diet_stats[diet]["count"] += 1
    if row["growth_rate"] is not None and row["growth_rate"] > -1e-6:
        diet_stats[diet]["growth_sum"] += row["growth_rate"]
        if row["growth_rate"] > 1e-6:
            diet_stats[diet]["can_grow"] += 1

print("\nGrowth rates by diet:")
for diet_name in sorted(diets.keys()):
    if diet_name in diet_stats:
        stats = diet_stats[diet_name]
        avg_gr = stats["growth_sum"] / stats["count"] if stats["count"] > 0 else 0
        print(f"  {diet_name:30s} {stats['can_grow']:3d}/{stats['count']:3d} models can grow (avg gr: {avg_gr:.4f})")

print(f"\nOutput files:")
print(f"  ✓ {summary_file}")
print(f"  ✓ {results_file}")
print(f"  ✓ {FLUXES_DIR}/ ({len(list(FLUXES_DIR.glob('*.json')))} flux files)")
print("="*80)
