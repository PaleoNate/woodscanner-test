# Wood Scanner

Compares an unknown wood with the InsideWood database and returns the most similar
families, orphan fossil genera, and genera. The results are woods to compare with the
specimen, not an identification.

## Files

| File | What it is |
|---|---|
| `wood_scanner.R` | The script. Edit the SETTINGS at the top and run it. |
| `characters.csv` | The characters compared and the InsideWood features behind each one. Use it as the scoring checklist. |
| `validation.R` | Accuracy test on living woods. Not needed to run the scanner. |
| `example_descriptions.txt` | Four fossils from the earlier scripts, in the new entry format. |
| `make_genus_tree.R` | How `data/genus_tree.tre` was made. |
| `data/` | `genus_tree.tre`, and encrypted copies of the InsideWood exports for the test page. To run the script yourself, add your own exports: `AllMH.tsv` (all modern hardwoods) and `AllFH.tsv` (all fossil hardwoods). |
| `web_driver.R` | Lets the test page (`index.html`) run `wood_scanner.R` in a web browser. Not needed in RStudio. |

**InsideWood data.** The data are not public. The copies here are encrypted, and are used with permission from
Elisabeth Wheeler (InsideWood) by people testing WoodScanner. To get your own copy, search InsideWood
(https://insidewood.lib.ncsu.edu/search) for "1p 2p" with 1 allowable mismatch and export the results, once for modern
and once for fossil hardwoods.

Packages: `install.packages(c("ape", "phytools", "dplyr", "ggplot2"))`

In RStudio, set the working directory to this folder before running
(Session > Set Working Directory > To Source File Location).

## The method in brief

1. **Characters.** 54 characters, all recorded by InsideWood for both fossil and modern woods.
   Classes with an order (such as ray width) are one ordered character. Ray composition is one unordered character.
2. **Numbers.** Each character becomes a number from 0 to 1. Absent = 0, variable = 0.5 (both states),
   present = 1. The classes of an ordered character are evenly spaced, and a wood with two classes gets their average.
   For ray composition, the difference between two woods is 1 - (classes shared / all classes in either wood).
3. **Empty cells.** Ordered and unordered characters with no class recorded are missing. Parenchyma types are absent
   if another type is recorded, and otherwise missing. Any other empty cell is read as absent in
   InsideWood records, and as missing in the unknown. If a wood has a general feature (301, 302 or 304) but none
   of the specific ones, the characters concerned are missing. Bars per perforation plate are missing in woods without scalariform plates.
4. **Rarity weights.** weight = -log2(share of living genera with that state). Each genus counts once.
   "Variable" is multistate: it counts towards both "present" and "absent", and gets the average of their two weights.
   Combinations of classes (ray width 1-3 and 4-10 cells) are states of their own.
5. **Similarity** = 1 - weighted average difference over the characters recorded in both woods.
   Each comparison takes the weight of the rarer of the two states. At least 10 shared characters.
6. **Families.** Each genus is represented by its most similar record. The 20 most similar living
   genera each give one vote to their family.
7. **Orphan fossils** (InsideWood gives no family) are ranked by similarity.
8. **Phylogenetic signal** in the chosen group: Blomberg's K on genus averages, 999 shuffles,
   false-discovery-rate correction. Tree: Smith & Brown (2018), as distributed in V.PhyloMaker2
   (Jin & Qian 2022), one species per genus. Signal does not change the similarity. It orders the mismatch chart,
   and the characters with signal (adjusted p < 0.05) are drawn beside the tree.
9. **Genera** in the chosen group are ranked by similarity, and their mismatches with the unknown are charted.

## Accuracy on living woods (validation.R)

Percentage of tests with the right answer in the list. No fossil was tested.

| Test | Characters used | Top 1 | Top 3 | Top 5 | Top 10 |
|---|---|---|---|---|---|
| Family (genus removed) | complete record, median 52 | 55 | 76 | 82 | 88 |
| Family | fossilized, median 24 | 51 | 70 | 77 | 84 |
| Family, always naming the largest families | none | 12 | 22 | 29 | 41 |
| Genus within its family (species removed) | complete record | 36 | 53 | 62 | 75 |
| Genus within its family | fossilized | 30 | 49 | 58 | 73 |

Fossilized: only the features present are listed, and the characters missing in a randomly chosen InsideWood
fossil are removed. Tests: 2,733 (family) and 1,001 (genus) complete; 2,696 and 987 fossilized.

Families with few genera are found much less often. The right family is in the top 5 for 36% of genera
(27% fossilized) from families of 2-5 genera, and 95% (90% fossilized) from families of over 60.

## Things to know

- Both InsideWood exports were made with the search "1p 2p with 1 allowable mismatch". Woods with
  neither growth-ring feature recorded are therefore missing from the data.
- InsideWood marks features of unknown state with "?", which are treated as missing. An empty cell for a
  present/absent character is read as absent. A small proportion of these may be features that were never described,
  so check important mismatches against the original publication. Wheeler et al. (2020) advise care with tyloses,
  crystals, aggregate rays and traumatic canals. In your own description, record these as absent (`a`) only if you are sure.
- For Cretaceous and Paleogene woods, Wheeler et al. (2020) advise caution with growth rings and porosity.
  To leave a character out, delete its rows in `characters.csv`.
- These features are not in `characters.csv`, mostly because Wheeler et al. (2020) describe them as unreliable
  or incompletely recorded: 23, 33-35, 57, 58, 63, 71-73, 95, 112, 113, 150-155, 157, 158, 163.

## References

- Blomberg SP, Garland T, Ives AR. 2003. Evolution 57: 717-745.
- IAWA Committee. 1989. IAWA Bulletin n.s. 10: 219-332.
- Jin Y, Qian H. 2022. V.PhyloMaker2. Plant Diversity 44: 335-339.
- Revell LJ. 2012. phytools. Methods in Ecology and Evolution 3: 217-223.
- Smith SA, Brown JW. 2018. American Journal of Botany 105: 302-314.
- Wheeler EA. 2011. IAWA Journal 32: 199-211.
- Wheeler EA, Gasson PE, Baas P. 2020. IAWA Journal 41: 412-462.
