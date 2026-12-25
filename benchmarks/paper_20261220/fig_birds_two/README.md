# Figure 2. Unrooted avian species trees

[SVG](birds48_pair.svg) and [PNG](birds48_pair.png) show the historical runs A and D from the [bird experiment](../../birds48_22_58_v1/README.md). The left panel displays the original ASTER2 tree. Solid red edges must be removed to satisfy the constraints, and dashed purple edges are additional removals. In the ASTER-PS tree on the right, green edges correspond to new splits. Red and blue symbols mark the 2+2 and 5+8 groups. Stars and circles identify sides A and B. Branch lengths serve only to show topology.

The figure uses fixed, archived coordinates. [draw.py](draw.py) reads labels, splits, layout and random constraints from the bird experiment. It generates both files with English labels. [check.py](check.py) independently reconstructs both trees from the SVG and verifies the splits, symbols, colors and PNG dimensions.

Run with Python 3.11+, Pillow, ReportLab, and the Poppler `pdftoppm` executable on PATH. The drawing script uses Windows Arial by default, with Liberation Sans as a fallback. Set `BIRD_FONT_DIR` to a directory containing `arial.ttf` and `arialbd.ttf` or `LiberationSans-Regular.ttf` and `LiberationSans-Bold.ttf`. The check alone needs only Pillow. From the package root run

```text
python -B benchmarks/paper_20261220/fig_birds_two/draw.py
python -B benchmarks/paper_20261220/fig_birds_two/check.py
```
