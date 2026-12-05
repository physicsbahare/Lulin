# Reproduce Stage 15

Run in the existing vertecs project tree with the original data mounted read-only in the workflow. Use the already installed Python and isolated spectroscopy tools. The audit reads original FITS headers and limited cutouts, saved IRAF output, existing Specreduce products, CALSPEC reference files, and the previously validated light curve. Each validator writes Stage 15 products only.

1. Run python stage15_final_validation/night1_audit/audit_night1.py.
2. Run OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python stage15_final_validation/period/validate_period.py. The period search uses the prior time series and the Night 1 cutout stress curves from step 1. The injection seed is 20261205.
3. Run python stage15_final_validation/night2/validate_spectra.py. The Night 2 report documents the saved product inputs.
4. Run python stage15_final_validation/assemble_stage15.py. It checks the saved archive SHA-256 and all ZIP CRCs, combines the measurement table, checks figure DPI and PDF headers, and verifies every archived byte against Stage 15 files.

Software versions and the audit summaries are stored in summary.json. Original failed and successful IRAF execution logs and the Specreduce run log are preserved in night2/logs. Original IRAF photometry logs and source products in Stage 13 remain available. Spectroscopy plots preserve masks as breaks. Detector images in PDFs retain their raster pixel content, with vector annotations where applicable. Generated numerical tables, image products and the ZIP remain on E_202.
