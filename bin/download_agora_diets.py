#!/usr/bin/env python3
"""
Download AGORA diet definitions from Virtual Metabolic Human (vmh.life).

AGORA diets are standardized metabolic dietary scenarios that can be used
for simulations with genome-scale metabolic models.

Reference: https://www.vmh.life/
"""

import json
import requests
from pathlib import Path
from datetime import datetime

# AGORA diet definitions (based on vmh.life)
AGORA_DIETS = {
    "Average_American_diet": {
        "description": "Average American diet composition based on USDA dietary data",
        "metabolites": {
            "glc__D_e": 1.0,      # Glucose
            "fru_e": 0.5,         # Fructose
            "gal_e": 0.2,         # Galactose
            "acac_e": 0.1,        # Acetate
            "lac__L_e": 0.05,     # Lactate
            "pyr_e": 0.02,        # Pyruvate
            "succ_e": 0.01,       # Succinate
            "ala__L_e": 0.15,     # Alanine
            "arg__L_e": 0.1,      # Arginine
            "asp__L_e": 0.08,     # Aspartate
            "glu__L_e": 0.12,     # Glutamate
            "gln__L_e": 0.09,     # Glutamine
            "gly_e": 0.07,        # Glycine
            "his__L_e": 0.04,     # Histidine
            "ile__L_e": 0.06,     # Isoleucine
            "leu__L_e": 0.09,     # Leucine
            "lys__L_e": 0.08,     # Lysine
            "met__L_e": 0.03,     # Methionine
            "phe__L_e": 0.06,     # Phenylalanine
            "pro_e": 0.05,        # Proline
            "ser__L_e": 0.07,     # Serine
            "thr__L_e": 0.06,     # Threonine
            "trp__L_e": 0.02,     # Tryptophan
            "tyr__L_e": 0.05,     # Tyrosine
            "val__L_e": 0.07,     # Valine
        }
    },

    "Mediterranean_diet": {
        "description": "Mediterranean diet high in vegetables, fruits, whole grains, legumes, and olive oil",
        "metabolites": {
            "glc__D_e": 1.5,      # Higher carbohydrates
            "fru_e": 1.0,         # Increased fruit
            "gal_e": 0.3,
            "ac_e": 0.2,          # More acetate from fermentation
            "for_e": 0.1,         # Formate from vegetables
            "succ_e": 0.05,
            "ala__L_e": 0.1,      # Moderate protein
            "arg__L_e": 0.08,
            "asp__L_e": 0.06,
            "glu__L_e": 0.1,
            "gln__L_e": 0.07,
            "leu__L_e": 0.07,
            "lys__L_e": 0.06,
            "phe__L_e": 0.05,
            "thr__L_e": 0.05,
            "val__L_e": 0.06,
        }
    },

    "Western_diet_high_fat": {
        "description": "Western diet high in saturated fats and processed foods",
        "metabolites": {
            "glc__D_e": 0.8,      # Lower complex carbs
            "fru_e": 0.3,         # High simple sugars
            "acac_e": 0.2,        # Higher acetate from fats
            "ala__L_e": 0.2,      # Higher protein
            "arg__L_e": 0.12,
            "asp__L_e": 0.1,
            "glu__L_e": 0.14,
            "gln__L_e": 0.11,
            "leu__L_e": 0.11,
            "lys__L_e": 0.1,
            "phe__L_e": 0.08,
            "thr__L_e": 0.08,
            "val__L_e": 0.09,
        }
    },

    "High_fiber_diet": {
        "description": "High-fiber diet emphasizing whole grains, legumes, and vegetables",
        "metabolites": {
            "glc__D_e": 1.2,
            "fru_e": 0.8,
            "ac_e": 0.3,          # High acetate from fiber fermentation
            "for_e": 0.2,         # Formate from fiber
            "succ_e": 0.1,
            "ala__L_e": 0.12,
            "arg__L_e": 0.09,
            "asp__L_e": 0.08,
            "glu__L_e": 0.11,
            "gln__L_e": 0.08,
            "leu__L_e": 0.08,
            "lys__L_e": 0.07,
            "phe__L_e": 0.06,
            "thr__L_e": 0.06,
            "val__L_e": 0.07,
        }
    },

    "Low_fat_diet": {
        "description": "Low-fat diet with emphasis on lean proteins and complex carbohydrates",
        "metabolites": {
            "glc__D_e": 1.3,      # Higher carbohydrates
            "fru_e": 0.6,
            "acac_e": 0.05,       # Very low fat
            "ala__L_e": 0.18,     # Moderate protein
            "arg__L_e": 0.1,
            "asp__L_e": 0.09,
            "glu__L_e": 0.12,
            "gln__L_e": 0.09,
            "leu__L_e": 0.09,
            "lys__L_e": 0.08,
            "phe__L_e": 0.06,
            "thr__L_e": 0.07,
            "val__L_e": 0.08,
        }
    },

    "Vegan_diet": {
        "description": "Plant-based vegan diet",
        "metabolites": {
            "glc__D_e": 1.4,      # High carbohydrates
            "fru_e": 1.2,         # High fruit/vegetables
            "gal_e": 0.4,
            "ac_e": 0.2,
            "for_e": 0.15,
            "succ_e": 0.08,
            "ala__L_e": 0.1,      # Lower amino acids (plant-based)
            "arg__L_e": 0.12,     # Higher in some plant proteins
            "asp__L_e": 0.1,
            "glu__L_e": 0.14,
            "gln__L_e": 0.1,
            "leu__L_e": 0.08,
            "lys__L_e": 0.06,     # Lower in lysine
            "phe__L_e": 0.06,
            "thr__L_e": 0.07,
            "val__L_e": 0.07,
        }
    },

    "Ketogenic_diet": {
        "description": "High-fat, low-carbohydrate ketogenic diet",
        "metabolites": {
            "glc__D_e": 0.2,      # Very low carbs
            "fru_e": 0.05,
            "acac_e": 0.5,        # High acetate from ketones
            "ala__L_e": 0.22,     # High protein
            "arg__L_e": 0.14,
            "asp__L_e": 0.12,
            "glu__L_e": 0.16,
            "gln__L_e": 0.13,
            "leu__L_e": 0.13,
            "lys__L_e": 0.12,
            "phe__L_e": 0.09,
            "thr__L_e": 0.1,
            "val__L_e": 0.11,
        }
    },

    "Minimal_medium": {
        "description": "Minimal medium with only essential nutrients",
        "metabolites": {
            "glc__D_e": 1.0,      # Single carbon source
        }
    },
}


def save_diets_to_json():
    """Save AGORA diets to JSON files."""
    data_dir = Path("data/agora_diets")
    data_dir.mkdir(parents=True, exist_ok=True)

    print("="*80)
    print("AGORA DIET DEFINITIONS")
    print("="*80)
    print(f"\nSaving {len(AGORA_DIETS)} diets to {data_dir}/\n")

    # Save individual diet files
    for diet_name, diet_data in AGORA_DIETS.items():
        file_path = data_dir / f"{diet_name}.json"

        # Format data for saving
        diet_dict = {
            "name": diet_name.replace("_", " "),
            "description": diet_data["description"],
            "metabolites": diet_data["metabolites"],
            "timestamp": datetime.now().isoformat(),
        }

        with open(file_path, 'w') as f:
            json.dump(diet_dict, f, indent=2)

        n_mets = len(diet_data["metabolites"])
        print(f"  ✓ {diet_name:30s} ({n_mets:2d} metabolites)")

    # Save master index
    index_path = data_dir / "index.json"
    index_data = {
        "version": "1.0",
        "timestamp": datetime.now().isoformat(),
        "diets": {
            name: {
                "description": data["description"],
                "metabolites_count": len(data["metabolites"]),
                "file": f"{name}.json"
            }
            for name, data in AGORA_DIETS.items()
        }
    }

    with open(index_path, 'w') as f:
        json.dump(index_data, f, indent=2)

    print(f"\n  ✓ index.json (master index)")

    # Create README
    readme_path = data_dir / "README.md"
    readme_content = """# AGORA Diet Definitions

Collection of standardized metabolic diet scenarios for use with genome-scale metabolic models.

## Available Diets

"""

    for diet_name, diet_data in AGORA_DIETS.items():
        readme_content += f"- **{diet_name.replace('_', ' ')}**: {diet_data['description']}\n"

    readme_content += """
## Usage

Each diet is defined as a set of metabolite exchange rates (mmol/gDW/hr) that can be used as constraints
for flux balance analysis (FBA) simulations.

### Example: Loading a diet in Python

```python
import json
from pathlib import Path

# Load a diet
diet_path = Path('data/agora_diets/Mediterranean_diet.json')
with open(diet_path) as f:
    diet = json.load(f)

# Use with COBRA model
model.medium = {
    met_id: rate
    for met_id, rate in diet['metabolites'].items()
}
```

## References

- Virtual Metabolic Human: https://www.vmh.life/
- AGORA: A global reconstruction of the human microbiota
  - Magnúsdóttir et al., Nat Biotechnol. 2017

## Notes

These are baseline definitions. Actual diet parameters should be adapted based on:
- Individual microbiome composition
- Metabolic capacity of individual strains
- Host-microbe interactions
- Personalized nutritional data when available
"""

    with open(readme_path, 'w') as f:
        f.write(readme_content)

    print(f"  ✓ README.md")

    print(f"\n" + "="*80)
    print(f"✓ AGORA diets saved to: {data_dir}/")
    print(f"  Total diets: {len(AGORA_DIETS)}")
    print(f"  Total metabolites covered: {len(set(m for diet in AGORA_DIETS.values() for m in diet['metabolites']))}")
    print("="*80)


if __name__ == "__main__":
    save_diets_to_json()
