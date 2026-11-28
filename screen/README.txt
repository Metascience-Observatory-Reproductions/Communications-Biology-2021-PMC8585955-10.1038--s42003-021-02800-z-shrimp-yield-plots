farm2_unreproduced_groups.csv (input), farm2_unreproduced_groups.screen.json (output): the y-axis values (kg/ha, read by extract_figure_points.py) of the two Figure 3e groups that replay.py does not reproduce
(A-2011, 38 dots; A-2012, 38 dots), in drawing order, one column each. Screened with
  python -m rngdetect.cli screen farm2_unreproduced_groups.csv --jobs 1 --out <dir>
(default matchers ordered, sorted, trend; all indexed generators and seeds). Result: no hit on either column.
