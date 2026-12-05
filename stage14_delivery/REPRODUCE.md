# Reproducing Lulin results

Use a fresh output tree under /mnt/E_202/Lulin_work and retain inputs under /mnt/E_202/lulin data. The compact archives contain source scripts, manifests, QC, measurements and plots. Large raw, calibrated and runtime files stay local.

- Stage 08. Run stage08_night1_preflight.py from the project repository with --root and --out. The supplementary header and archival audit is stage08_preflight/preflight.py.
- Stages 09–10. Follow stage09_software/IRAF.md and run stage10_iraf/run.sh using its workspace-local packages. Relative spectroscopic extraction requires no absolute flux calibration.
- Stage 11. Use stage09_software/specreduce-env and stage11_specreduce/stage11_cross_validation.py. The Stage 11 methods specify its flags and input paths.
- Stage 12. Retrieve the original supplied Drive folder into stage12_imaging/inputs/flat. Run calibrate.py, then validate_wcs.py with the Gaia cone query saved in gaia_dr3.tsv.
- Stage 13. Run measure.py, analyze.py, sensitivity.py, and iraf_compare.py in that order. The IRAF script creates a separate working directory for phot. Its task logs accompany the results.
- Stage 14. Run spectra_figures.py, then package_results.py. The shared-grid plot uses stage11_specreduce/stage14_compare_spectroscopy.py.

Python and application version lists accompany the archives. The existing phd environment was read-only. All added packages were installed in workspace-local environments or unpacked locally.

Create the Specreduce environment with python -m venv stage09_software/specreduce-env. Install the pinned environment with its bin/python -m pip install -r stage09_software/specreduce_requirements.txt. The corresponding astrometry requirements reproduce the optional index-solver attempts. Gaia validation and imaging run with the recorded read-only Python environment. No astronomy files were uploaded as part of source publication.
