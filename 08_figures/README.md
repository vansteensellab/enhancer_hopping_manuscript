# 08_figures

Prints the saved figures to PDF, one file per figure and one page per panel, each page as large as the panel is in the
figure. The PDF is vector; only contact maps and domainograms are bitmaps.

| Path | What it is |
|---|---|
| `figures/` | the 12 figures (`<file>.json`: layout, panel settings and legend; `<file>.js`: the same for the renderer); `index.tsv` lists them |
| `render.html`, `render.js` | draw one figure and cut it into its panels |
| `render_figures.R` | prints every figure (or the ones named) to `pdf/` with headless Chrome |
| `explorer/` | the part of the figure tool that draws these figures: 45 files, 20 MB (the full tool is 74 MB) |

```r
Rscript 08_figures/render_figures.R                 # every figure, about a minute each
Rscript 08_figures/render_figures.R 05_Figure_5     # one figure
Rscript 08_figures/render_figures.R --full          # also the whole figure on one page, pdf/<file>_full.pdf
```

Needs Google Chrome or Chromium (set `CHROME` if it is not in a standard location). Output: `pdf/<file>.pdf`.

`01_Figure_1_new` to `07_Figure_7` are Figures 1-7, `08_Supplementary_Figure_S1` to `12_Supplementary_Figure_S5` are
Supplementary Figures S1-S5. A legend or key that was moved out of its panel appears on the page of the box it sits in;
a box that holds only such keys gets a page of its own after the lettered panels.

## explorer/

The figure tool's drawing code with only the data the 12 figures read. It was reduced in two steps, each checked by drawing
every figure and comparing the result with the full tool's, which must be identical:

1. Every script and data file of the tool was left out in turn; 22 that no figure needs were dropped.
2. The data files that remain were cut to the parts the figures read, recorded while the figures were drawn; parts no figure
   reads were removed (for example the screens, runs and genes the figures do not show).

So this copy draws exactly the released figures and nothing else; other figures or settings may need data that is not here.
Its data were exported from the analyses that folders 02-06 reproduce; the ChIP-seq, CTCF-site and gene tracks along the
locus are the exception (they are not yet made by a script here).
