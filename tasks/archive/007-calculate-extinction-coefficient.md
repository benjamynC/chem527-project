# 007: Calculate relative extinction coefficients

**Status:** done

- **Created:** 2026-11-12
- **Updated:** 2026-11-22
- **Due:** 2026-11-22, 11:59 pm, after task 006

## Goal

The weighted, relative extinction coefficients for both protein catagories for *N. nigricollis* are calculated using the sequence and abundance information from the proteome data (Kazandjian et al.) using protein extinction coefficient calculations for 214 nm from Kuppers & Gruppen (2007). non-PLA2 proteins are assumed to be 3FTx and the extinction coefficient, weighted by distribution of 3FTxs for that species, is used.

## Progress log

11/22 task 007 added to working-draft.ipynb. extinction coeefficients for calculation are sourced from Kuppers & Gruppen (2007) [doi.org/10.1021/jf070337l](https://doi.org/10.1021/jf070337l) accessed 11/22. A comparison with reported mol% PLA2 from Nguyen et al. (an external, independent check) and Kazandjian et al. (an internal, non independent check) both indicate over-estimation of PLA2 by the methods done here.

## Outcome

for the `FIRST_SPECIES`, *N. nigricollis*, the mol% PLA2 was found to be 22.7 ± 2%. This is compared to the independent check at 16.3 mol% and the non-independent check at 16.9 mol%, and is higher than both. This deviation could be influenced by one of several known limitations:

- the presence of many cysteine disulfide bonds, which is stated in the Kuipers & Gruppen paper to change the extinction coefficient from what they reported for free cysteine.
- they report extinction coefficients at 214 nm, while this is at 220 nm.
- Overlapping peaks cannot be seperated by LC-UV chromatogram analysis, if they are present, which could artificially increase the area% assigned to PLA2
