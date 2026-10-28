@echo off
REM ============================================================
REM  UranoDyne — Windows environment setup
REM  Run this once from Anaconda Prompt inside the UranoDyne folder
REM  Usage: setup.bat
REM ============================================================

echo.
echo  UranoDyne / IrenBLink — MWVO
echo  Environment setup for ATOP / Windows 11
echo ============================================================

REM -- Activate conda env (or create it if missing)
call conda activate uranodyne
if errorlevel 1 (
    echo.
    echo  [!] uranodyne env not found. Creating it now...
    call conda create -n uranodyne python=3.11 -y
    if errorlevel 1 (
        echo  [!] Failed to create env. Check conda base environment is healthy.
        echo      Fix: conda install --revision 0
        echo      Then: conda clean --all
        echo      Then re-run setup.bat
        pause
        exit /b 1
    )
    call conda activate uranodyne
)

echo.
echo  [1/4] Conda env: uranodyne active
echo.

REM -- Install fita (MWVO output format package — uranodyne depends on it)
echo  [2/4] Installing fita package...
echo  NOTE: fita must be cloned from https://github.com/Astroobserver11/MWVO_FITA
echo        and pip installed from source if not yet on PyPI.
echo.
REM pip install git+https://github.com/Astroobserver11/MWVO_FITA.git

REM -- Install Python dependencies
echo  [3/4] Installing Python packages...
pip install ^
  astropy astroquery pyvo reproject astroalign ^
  photutils sep ccdproc scikit-image Pillow ^
  matplotlib APLpy PyQt5 ^
  pandas prefect h5py ^
  anthropic arxiv ads python-docx ^
  requests fitsio numpy scipy ^
  pywwt pyregion umap-learn

echo.
echo  [4/4] Creating local directories...
if not exist "data"         mkdir data
if not exist "output"       mkdir output
if not exist "catalogues"   mkdir catalogues
if not exist "docs"         mkdir docs

echo.
echo ============================================================
echo  Setup complete.
echo.
echo  Next steps:
echo    1. Install fita from MWVO_FITA repo (see step 2 above)
echo    2. python -m uranodyne.cli --help
echo    3. Edit config.yaml (target field, paths)
echo    4. python -c "from uranodyne.pipeline import IrenBLink; ib = IrenBLink(ra_deg=246.48, dec_deg=-24.38, radius_arcmin=60); ib.fetch()"
echo ============================================================
echo.
pause
