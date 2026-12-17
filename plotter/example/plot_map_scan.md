# Plotting option-4 frequency scans

Run `plot_map_scan.py` from the repository root with Python 3.9 or later,
NumPy and Matplotlib. The script uses the headless Agg backend. MP4 output
requires FFmpeg on `PATH` with H.264 encoding support. GIF output uses Pillow.

Generate the example if needed with `./plume.e inputs/example/map_scan_parallel_firehose.in`.
Keep the index and its associated map and root files together.

```bash
index=data/example/dispersion_map_scan_parallel_firehose.index

# Plot the first indexed frame, then export frame 59 as a PDF.
python3 plotter/example/plot_map_scan.py "$index"
python3 plotter/example/plot_map_scan.py "$index" --frame 59 --format pdf

# Render the full scan at five frames per second.
python3 plotter/example/plot_map_scan.py "$index" \
    --frequency-norm kpar_va --color-scale global --movie mp4 --fps 5

# Animate frames 56, 58 and 60 with a fixed frequency window.
python3 plotter/example/plot_map_scan.py "$index" \
    --start 56 --stop 60 --stride 2 --movie gif --xlim -3 3 --ylim -3 0.5

# Draw contours and only the nonnegative-frequency root markers.
python3 plotter/example/plot_map_scan.py "$index" \
    --frame 59 --contour-only --positive-roots --frequency-norm omega_ref
```

The index determines frame order and file paths. The stop index is inclusive.
Without `--movie`, a range produces one static file per selected frame.
The default directory is `figures/map_scan`. Static filenames append a
six-digit index to the index file stem. Movies use the stem alone. Use
`--output-dir` to keep different renderings of the same frames.

`--frequency-norm auto` follows the map window, using cyclotron units for
legacy maps. In `kpar_va` display units, both map axes and both root coordinates
are divided by `kpar / sqrt(betap * alphS_1)` for `rho_ref`, or by `kpar` for
`d_ref`. The divisor must be positive and finite. The stored `frequency_scale`
describes map construction and can differ from this display conversion.

Colors represent column 3 directly. By default the 1st and 99th percentiles
of finite samples across the selected frames set the contour range.
Use `--color-scale local` for per-frame contrast or `--cmin` and `--cmax`
for fixed limits. Axis limits span the selected grids. All recorded roots
within the axes are visible by default. `--no-roots` skips reading root files.

Selected grids are held in memory. Pillow also buffers GIF frames.
For large scans, limit the range or increase `--stride`. Run
`python3 plotter/example/plot_map_scan.py --help` for all controls.
