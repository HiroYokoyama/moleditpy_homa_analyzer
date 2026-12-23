# Changelog

Compiled from the GitHub release notes, pull requests and git history. Dates
are those of the GitHub releases.

## 0.1.7 — 2026-12-24

### Wrong results

- **0.1.6 and earlier: the table and both CSV exports could keep the values of the structure before an edit.** With nothing drawn in 3D (labels and spheres off and no ring selected, or no ring with HOMA parameters), moving an atom or changing a bond length in the same molecule was not noticed. The panel now follows the coordinates, and both exports compute the values again first. CSV files that were exported after an edit with the labels switched off should be exported again. With the default settings the values were updated.

### Fixes

- Metal complexes loaded from an XYZ file, such as metalloporphyrins, no longer give "The molecule has no rings".
- The "Aromatic" column of the CSV no longer depends on the flags that an MMFF optimization leaves on the molecule (azulene was exported as not aromatic). HOMA itself does not use them.

## 0.1.6 — 2026-12-16

- `PLUGIN_SUPPORTED_PYTHON_VERSION` is now `">=3.9"` (was `">=3.9, <3.15"`): the plugin no longer declares an upper Python bound, so the Plugin Installer stops warning on Python 3.15 and later. Metadata only; no code or behaviour changes.

## 0.1.5 — 2026-12-14

- Metadata release: added CITATION.cff so Zenodo records list the
  correct author. No code or behaviour changes.

## 0.1.4 — 2026-10-31

- The plugin's Zenodo DOI was added to its metadata and to the README. No changes to the analysis itself.

## 0.1.3 — 2026-10-31

- Version bump only; no changes to the plugin.

## 0.1.2 — 2026-10-31

- On MoleditPy 5.1.2 and later, the geometry warning trusts the host's optimization label as it stands. That version keeps the label in step with the structure — it is cleared when the structure is replaced and carried through undo/redo and project files — so a force-field structure brought back by redo or opened from a project is warned about again. In 0.1.1 such a label was treated as stale, because the host's own tag on the molecule does not survive those routes, and the warning was missing. Older or unknown hosts keep the 0.1.1 rules, with the remaining gap documented in the README.

## 0.1.1 — 2026-10-31

- A force-field warning left over from a previous structure is no longer shown for a newly loaded one. MoleditPy kept the last optimization method when the structure was replaced, so a file opened after an MMFF optimization still carried the warning. A label is now tied to the molecule it was produced from, and one whose molecule is gone is ignored.

## 0.1.0 — 2026-10-31

- A ring center can carry a sphere colored by the ring's HOMA value on a gradient, with a legend. The 3D labels are drawn by Qt, and are white by default.
- The bond lengths of the selected rings can be exported as CSV, or of all rings when nothing is selected: each bond's atoms, type, length, R_opt, α and its HOMA term.
- Selecting rows in the ring table highlights those rings in the 3D view. A Clear selection button removes the highlight.
- The panel's ring table and its style tabs sit in a splitter, so their relative heights can be adjusted.

## 0.0.1 — 2026-10-31

- First release. The HOMA index of every ring in the 3D structure is computed from the 3D coordinates, over RDKit's smallest set of smallest rings, with the parameters of Krygowski (1993). A ring containing a bond type that has no parameters shows n/a. For rings whose bonds are all of one type, HOMA is also split into its EN and GEO terms.
- Each ring center is labelled in the 3D view, and the rings are listed in a dock on the right. The list exports to CSV, and the label color, font, size and precision can be set.
- A warning appears when the structure's last optimization was a force field, because HOMA assumes a quantum-chemically optimized geometry.
- The formula, parameters and EN/GEO split were checked against the literature: the tests reproduce the published benzene value, HOMA 0.979 for all C–C bonds at 1.397 Å.
