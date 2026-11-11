# AGORA Diet Definitions

Collection of standardized metabolic diet scenarios for use with genome-scale metabolic models.

## Available Diets

- **Average American diet**: Average American diet composition based on USDA dietary data
- **Mediterranean diet**: Mediterranean diet high in vegetables, fruits, whole grains, legumes, and olive oil
- **Western diet high fat**: Western diet high in saturated fats and processed foods
- **High fiber diet**: High-fiber diet emphasizing whole grains, legumes, and vegetables
- **Low fat diet**: Low-fat diet with emphasis on lean proteins and complex carbohydrates
- **Vegan diet**: Plant-based vegan diet
- **Ketogenic diet**: High-fat, low-carbohydrate ketogenic diet
- **Minimal medium**: Minimal medium with only essential nutrients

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
