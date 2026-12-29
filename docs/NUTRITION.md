# Eating and exertion

In walk mode, press **E** near a plant to harvest a reproductive part or
look for one that the wind has detached. **G** picks up a loose part or
drops it. **X** eats one mouthful. **U** stows the item or retrieves the
last one, and **T** throws the held item. Retrieve stowed food before eating.

Walk hints show **Hungry** below 1.2 MJ of stored energy. **Digesting**
appears instead if the current meal contains enough energy to cover that
shortfall before further exertion. **Thirsty** accounts for water needed to
clear salt already absorbed. Running, wading, climbing and hauling a load
increase the cost of travel. Chill adds to energy demand, heat increases
water loss, and low reserves make it harder to sustain a pace.

## What a bite transfers

Foliage computes each detached part's wet and dry reserves from living
storage cells at harvest. Shape alone grants no food. A bite removes up to
85 g of those reserves in their current proportions. Each bite takes one
second to chew. The stomach holds 700 g and needs at least 10 g of room to
start another bite. The same body loses mass, radius and drag area as the
player eats. Structural material stays on the body.

The simulation uses these gameplay fractions of fresh edible dry mass.

| Storage tissue | Starch | Lipid | Protein | Pulp fibre |
| --- | ---: | ---: | ---: | ---: |
| Seed head | 72% | 4% | 13% | 11% |
| Cone | 30% | 29% | 22% | 19% |
| Coconut cluster | 32% | 43% | 8% | 17% |

For equal fresh dry mass a seed head releases more energy in the first
minute, while coconut tissue supplies more over the whole meal. The plant
system ages detached food with temperature, humidity and immersion. At
ingestion, a fraction equal to the square of the spoilage value becomes
inert residue. At 0.8 spoilage, for example, 36% of fresh fuel remains.
Fully spoiled items are rejected. Residue and pulp fibre occupy space
until they pass out of the stomach.

## Resource accounting

[Digestion](../src/physics/engine/ingestion.h) releases a fraction
`1 - exp(-dt / tau)` of each compartment. Time constants in simulated
seconds are 75 for liquid, 540 for starch, 720 for protein, 1200 for lipid
and 2100 for residue. Starch and protein each supply 16.7 MJ/kg of
absorbed mass, lipid supplies 37.6 MJ/kg and residue supplies zero.
No usable reserve changes at the instant of a bite.

Wet mass includes its dissolved salt. Only solvent can replenish the
player's water. Absorbed salt clears with a separate 180 s time constant
and costs 39 g of solvent per gram of salt. When solvent runs out,
uncleared salt remains in the player. A later drink can pay that cost.
For example, after complete absorption and clearance, 80 g of liquid with
2.8 g of salt adds 77.2 g of solvent and spends 109.2 g on clearance.
This example assumes there is enough water and excludes sweat and overflow.

`Player::advance` returns a `NutritionFlux` covering the elapsed time.
It distinguishes requested energy from actual expenditure and tracks
losses at the 6 MJ fuel and 2 kg water limits. These balances hold
between bites, including when a store empties or fills.

- Initial stomach dry mass equals final stomach dry mass plus `dryOutKg()`.
- Initial stomach and absorbed salt equals the final total plus `saltOutKg`.
- Initial body water and stomach solvent equals the final total plus
  `waterOutKg()`, which includes sweat, clearance water and overflow.
- Initial stored and pending energy equals the final total plus `spentJ`
  and `spillJ`.

The accounting ends at the player boundary. It does not return sweat,
residue or metabolic byproducts to terrain or weather. The coefficients
are for game balance. Checkpoints from before version 12 load existing
dry stomach contents as starch, preserving their original energy value.

## Checks

Run `python3 tests/run_features.py nutrition player grip` from the repository
root. The nutrition suite checks each transfer, limits and malformed input,
compares mixed meals during a 180 s walk at 30, 60 and 120 Hz, and tests
an hour at full starting reserves against a 0.1 s reference.
