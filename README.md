# loop-hub-graphs

Draws a "flower" diagram of chromatin loop hubs. Each chromosome is a row. Loops that share anchors are grouped into **hubs** (green circles), each loop is drawn as a **petal** coming out of its hub, and **trans contacts** between chromosomes are drawn as dotted purple lines between hubs.

## How the diagram is built

1. **Rows:** chromosomes are placed top to bottom in alphabetical order, alternating left and right of the centre.
2. **Hubs:** on each chromosome, loops are joined into connected groups (loops sharing an anchor point). Each group is a hub, labelled `H1`, `H2`... in genomic order and spaced 2.5 units apart, moving outward from the centre.
3. **Petals:** each loop in a hub is a petal fanned outward. Petal size grows with loop length relative to the chromosome length.
4. **Trans lines:** each trans contact connects the hubs holding its two anchors. If an anchor isn't a hub anchor, the line goes to that chromosome's first hub.

## Requirements

```bash
pip install pandas numpy matplotlib networkx
```

## Input files

All files are whitespace-separated with **no header**.

| Option | File | Columns |
|---|---|---|
| `-i` | Cis loops | `chrom1 start1 end1 chrom2 start2 end2` (extra columns ignored, so a BEDPE works) |
| `-t` | Trans contacts | `chrom1 start1 end1 chrom2 start2 end2 score` |
| `-s` | Chromosome sizes | `chrom size_bp` |
| `-p` | PTUs (optional) | `chrom start end ptu_id score strand` |

Anchor positions are the midpoints of each start–end pair. For a trans line to land on the right hub, its anchor midpoints must match the cis loop anchor midpoints exactly.

## Usage

```bash
# All chromosomes in the files
python pflowerTransloopSpaced.py -i cis_loops.bedpe -t trans_contacts.bedpe -s genome.chrom.sizes -o hubs.png

# Only some chromosomes, with loop coordinate labels
python pflowerTransloopSpaced.py -i cis_loops.bedpe -t trans_contacts.bedpe -s genome.chrom.sizes \
    -c LmxM379c_chr.01 LmxM379c_chr.02 LmxM379c_chr.03 --label_loops -o hubs_chr1-3.png
```

Without `-o`, the plot opens in a window instead of being saved. The output is saved at 300 dpi, and the file extension decides the format (`.png`, `.pdf`, `.svg`).

### Options

| Option | Meaning |
|---|---|
| `-i`, `--cis_input` | Cis loop file (required) |
| `-t`, `--trans_input` | Trans contact file (required) |
| `-s`, `--sizes` | Chromosome sizes file (required) |
| `-o`, `--output` | Output image file |
| `-c`, `--chroms` | Chromosomes to show, separated by spaces |
| `--label_loops` | Writes each loop's coordinates (e.g. `12k-202k`) on its petal |
| `-p`, `--ptus` | PTU file (read but not drawn yet) |
| `--label_ptus` | Reserved for PTU labels (not used yet) |

### Layout settings in the script

| Setting | Default | Meaning |
|---|---|---|
| `HUB_SPACING` | 2.5 | Horizontal gap between hubs on one chromosome |
| `LEFT_X` / `RIGHT_X` | -2.5 / 2.5 | Where the first hub sits on left / right rows |
| Row step | 7.5 | Vertical gap between chromosomes (`chrom_y_positions`) |
| `figsize` | 22 × 14 | Figure size in inches |

## Notes

- Chromosome names are only written on rows without loops. The label line for rows with hubs is commented out in the script, so un-comment it if you want every row named.
- The plot area is fixed at x = -15 to 15. A chromosome with more than about 5 hubs will run off the edge, so reduce `HUB_SPACING` or widen `ax.set_xlim`.
- The PTU options are read in but nothing is drawn from them yet.

