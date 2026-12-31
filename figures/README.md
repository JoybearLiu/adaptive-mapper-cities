# Drawing the manuscript figures

After a full rebuild or a verified import with archived results, run from the repository root using a separate Python 3.12 environment for plotting. The original figures used Segoe UI on Windows. The scripts fall back to Helvetica when the font is unavailable. Font metrics can change the spacing.

```sh
python -m pip install -r figures/requirements.txt
python figures/prepare_plot_data.py
python figures/prepare_plot_data.py --check
python figures/adaptive_figures.py
```

The extraction script selects the required fields from 26 result and input tables. The check compares the local extract to those tables. The last command creates Figures 1–4, 7 and 8 as individual PDFs and combines them in `figures/figures.pdf`. The PDFs and the local extract are ignored by Git.

Figures 5 and 6 require the original map exports. These are not distributed. To include both figures, place the following authorized images with their original dimensions in this directory and run `python figures/adaptive_figures.py --with-maps`. The map crops use fixed coordinates.

- nodes_10_13_geography.png
- node_62_geography.png
- node_68_geography_colored.png

The spatial calculations in the numerical analysis use the centroid table and do not require these images.
