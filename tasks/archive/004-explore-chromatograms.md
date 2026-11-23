# 004: Explore the chromatograms

- **Status:** done
- **Created:** 2026-11-12
- **Updated:** 2026-11-21
- **Due:** 2026-11-22, before task 005

## Goal

Establish tasks 004-007 created with the following goals, mapping the plan through to the workin draf submission: 004 creates the project notebook and does an initial look at the raw data, 005 chooses one example species to work with for the working draft submission, and does baseline correction and axis alginment of its HPLC data, 006 does the peak integration of PLA2 peaks and non-PLA2 peaks, 007 determines the extinction coefficient for both catagories of proteins for that species and gets relative concentrations from the HPLC data.

Make a project workbook file `working-draft.ipynb`, in the top folder of the repository. This is the main porject notebook until the working draft submission on 11/22/26. The project notebook opens all the raw chromatogram files, lists their length and units, and produces chromatogram plots. No base corrections, modifications, or time allignment changes are done at this stage. The raw proteome data is opened, and the length, what information is provided per row, and the units are reported per file.

## Progress log

11/12 tasks 004-007 created.
11/12 working-draft.ipynb created and Arrahman data read.
11/21 tasks updated to start with only one species for the working draft. Task 008 added: confirm working draft is ready for submission and submit.
11/21 read of Kazandjian data added in working-draft.ipynb. Chromatograms of Arrahman data reported as A/Amax for each wavelength to allow both A220 and A254 traces to be clearly visible on one graph despite large differences in magnitude.

## Outcome

five HPLC-UV data files, one for each species, each with 4000 rows were one row is one time point measurement, and with absorbance reported at 220 and 254 nm (unknown absorbance units). No empty cells, all time steps evenly spaced at 0.005 min/step, and no detector saturation. Baseline drift will need to be corrected for in task 005

five proteome files, one for each species, with reports under `aligment` or `for alignment` tabs, where one row is one protein in the proteome, and with % abundance, toxin type, subtype if 3FTx, and protein sequence reported for each.
