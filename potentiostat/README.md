# potentiostat

Scripts and data for CHI660D (potentiostat) EIS and chronoamperometry. Run everything from this folder.

## Adding data

1. **Export the data**
   - Export from the CHI software as .csv (keep the .bin too).
2. **Add to today's folder**
   - Put the files in a folder named for the day you measured and what you did, creating it if it's new:

     ```
     data/MMDD_what-we-did/
     data/1207_eis_chip1_post_growth/
     ```

3. **Rename the files**
   - Run the rename script on your folder. It reads date, technique and Init E from the CSV header and guesses chip/pad from the old name (chip1, chip_1, pad8, pad_8).
   - It then asks file by file for anything else (pre/post growth, tags) and only renames after you confirm the plan.
   - The ocp tag (Init E set to the OCP measured just before the scan) defaults to yes. The preE tag (Init E set to a previous run's OCP) is rare and almost always no.

     ```
     python rename_data.py data/<your folder>
     ```

     Result:

     ```
     1207_c1_p8_post_eis_E173_preE.csv
     ```

4. **Check pad sizes**
   - Pads 1-2 = 10 um, 3-5 = 35 um, 6-8 = 500 um (details in data/README.md).

## Plotting

- **Plot a file or folder**
  - Output goes to plots/<folder>/. The name can be just the file name (no path or .csv) if it's unique under data/:

    ```
    python plot_echem.py 1207_c1_p8_post_eis_E173_preE
    ```

- **Compare EIS files**
  - Overlays the files and prints an impedance table vs the first file (default 100-300 Hz). Full paths are needed for now:

    ```
    python compare_eis.py REF.csv OTHER.csv [OTHER2.csv ...] [--fmin 100] [--fmax 300] [-l "label" ...]
    ```
