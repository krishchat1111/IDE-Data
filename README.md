# How insulin-degrading enzyme opens, in two static structures

## Question

How differently are the two halves of human insulin-degrading enzyme (IDE) arranged in its insulin-bound, partially closed state (PDB 6B3Q) and its open state (PDB 6BF8)? And do these static cryo-EM models show R668 touching D309 or E381, or is that latch visible only in simulations, as Mancl et al. (2026) report?

## Data

| PDB ID | Subunit states | Insulin in the model | Resolution | Source |
|---|---|---|---|---|
| [6B3Q](https://www.rcsb.org/structure/6B3Q) | A: pC, B: pC | yes | 3.7 Å | Zhang et al. 2018 |
| [6BF8](https://www.rcsb.org/structure/6BF8) | A: pO, B: O | no | 4.2 Å | Zhang et al. 2018 |

O is open, pO partially open and pC partially closed. Zhang et al. label the 6BF8 dimer pO/O. I assigned the individual chains by how much surface is buried between the two halves: about 600 Å² in chain B and 2,200 Å² in chain A. That calculation was done separately and is not part of this repository.

## Methods

- **Domains.** D1 is residues 43–285, D2 286–515, the linker 516–544, D3 545–768 and D4 769–1016 (Mancl et al. 2026, Fig. 1). IDE-N is D1 and D2; IDE-C is D3 and D4.
- **Domain centers.** Each center is the average Cα position of the domain, using only the 937 residues modeled in all four IDE chains. The D1–D4 distance and the D1–D2–D3–D4 dihedral are measured between these centers.
- **Rigid-body motion.** Each chain was superposed on 6B3Q chain A by least squares, using the Cα atoms of IDE-C only. A second fit, of IDE-N alone, gives the angle IDE-N rotated.
- **Latch test.** Contacts are measured between the side-chain nitrogens of R668 (NE, NH1, NH2) and the side-chain oxygens of Asp and Glu. A contact is 4 Å or less, and a near miss is 6 Å or less.

## Results

### 1. Domain positions

| Structure | Chain | State | D1–D4 distance (Å) | D1–D2–D3–D4 dihedral (°) |
|---|---|---|---|---|
| 6B3Q | A | pC | 31.88 | −20.81 |
| 6B3Q | B | pC | 31.80 | −21.20 |
| 6BF8 | A | pO | 35.56 | −23.03 |
| 6BF8 | B | O | 55.18 | −37.53 |

*Table 1. Full file: [results/table1_coordinates.csv](results/table1_coordinates.csv)*

The D1–D4 distance is about 23 Å longer in the open subunit than in 6B3Q, and the dihedral is 16–17° larger in size. The two pC subunits differ by 0.1 Å and 0.4°. Mancl et al. give 55.1 Å as the largest D1–D4 distance previously seen in an O subunit, close to the 55.2 Å here.

The pO subunit differs from 6B3Q by about 3.7 Å and 2°. Zhang et al. describe differences of 5–24 Å and 7–17° for the pO and O states, so this subunit falls below their range. I have not resolved why.

### 2. Movement of IDE-N relative to IDE-C

![Line chart of how far each residue moves after IDE-C is superposed. IDE-N moves up to 44 Å in the open subunit, and IDE-C stays within about 3 Å in every chain.](figures/figure1_displacement.png)

*Figure 1. Cα displacement of each residue after superposing IDE-C on 6B3Q chain A.*

| Compared with 6B3Q A | State | Whole-chain RMSD (Å) | IDE-N RMSD after IDE-C fit (Å) | IDE-N rotation (°) | IDE-N RMSD after its own fit (Å) |
|---|---|---|---|---|---|
| 6B3Q B (baseline) | pC | 0.75 | 0.86 | 0.42 | 0.83 |
| 6BF8 A | pO | 1.83 | 3.66 | 6.14 | 1.30 |
| 6BF8 B | O | 10.13 | 22.84 | 42.16 | 1.44 |

*Table 2. Full file: [results/table2_rigid_body.csv](results/table2_rigid_body.csv)*

IDE-N rotates about 42° in the open subunit and 6° in the partially open one, against 0.4° between the two pC subunits. Fitting IDE-N on its own lowers its RMSD in the open subunit from 22.8 Å to 1.4 Å, so most of the change is IDE-N moving as one piece.

### 3. The R668 latch

![Bar chart of the distance from R668 to D309 and E381 in each chain. Every distance is above the 4 Å contact cutoff.](figures/figure2_latch.png)

*Figure 2. Shortest distance from an R668 side-chain nitrogen to a side-chain oxygen of D309 or E381.*

| Structure | Chain | State | R668–D309 (Å) | R668–E381 (Å) | R668–R311, CZ–CZ (Å) | Asp or Glu within 4 Å of R668 |
|---|---|---|---|---|---|---|
| 6B3Q | A | pC | 5.56 | 8.84 | 4.53 | none |
| 6B3Q | B | pC | 4.85 | 9.99 | 4.75 | D378 (3.5 Å) |
| 6BF8 | A | pO | 4.46 | 8.20 | 5.60 | none |
| 6BF8 | B | O | 17.99 | 13.51 | 18.19 | none |

*Table 3. Full file, with Cα–Cα distances and B-factors: [results/table3_latch.csv](results/table3_latch.csv)*

R668 is not within 4 Å of D309 or E381 in any chain, which agrees with Mancl et al. In the open subunit the Cα atoms are 25 Å (D309) and 21 Å (E381) apart, too far for the side chains to reach each other. In the other three chains D309 is a near miss, at 4.5–5.6 Å.

In 6B3Q chain B, R668 is 3.5 Å from D378, which is also in D2. The same pair is 5.2 Å apart in 6B3Q chain A, so this is an observation about one model, not a general result.

## Interpretation

<!-- TODO(human): 6 to 9 sentences in your own words, two or three for each result above. -->

## Limitations

- **Resolution.** At 3.7 and 4.2 Å, side-chain positions are uncertain. R668 is poorly defined in 6BF8 chain A, where its B-factor is 277 against a chain median of 203, and that is also the chain with the closest D309 near miss.
- **Baseline.** Both pC subunits come from the same map. 6BF8 is a separate, lower-resolution map, so comparisons with it carry more uncertainty than the baseline suggests.
- **Static models.** Each structure is a snapshot. It cannot show contacts that form briefly, which is what the simulations of Mancl et al. address.
- **Approximate centers.** Cα averages stand in for true centers of mass.
- **Scope.** This covers two structures, and I did not analyze the cryo-EM maps themselves.

## How to run

Developed with Python 3.15.2.

```bash
git clone https://github.com/krishchat1111/IDE-Data.git
cd IDE-Data
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

python -m src.download             # fetch both structures from RCSB
python -m src.structure            # print each chain's residues and gaps
python -m src.domain_coordinates   # Table 1
python -m src.rigid_body           # Table 2
python -m src.plot_displacement    # Figure 1
python -m src.latch                # Table 3
python -m src.plot_latch           # Figure 2
python -m pytest                   # tests
```

## Next steps

- Compare the pO subunit with the values in Supplementary file 4 of Zhang et al. (2018).
- Add the other IDE structures from Zhang et al. (2018) and Mancl et al. (2026), and plot D1–D4 distance against dihedral for every subunit.
- Repeat the latch test on a closed-state crystal structure such as 2G47, whose interface side chains Mancl et al. describe as poorly placed for these contacts.

## References

- Zhang Z, et al. (2018). Ensemble cryoEM elucidates the mechanism of insulin capture and degradation by human insulin degrading enzyme. *eLife* 7:e33572. https://doi.org/10.7554/eLife.33572
- Mancl JM, et al. (2026). Characterization and modulation of human insulin degrading enzyme conformational dynamics to control enzyme activity. *eLife* 14:RP105761. https://doi.org/10.7554/eLife.105761

## Acknowledgments

I designed the analysis and specified each function; Claude Code helped write and test the code.
