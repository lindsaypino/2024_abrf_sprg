@echo off
REM ============================================================
REM  DIA-NN 1.8.1 full search  (A/B/C, MBR enabled)
REM  Reuses the predicted library from the validation run,
REM  so NO deep-learning prediction happens here (skips ~3.3 h).
REM  Data:  42 Exploris 480 DIA runs (A/B/C)
REM  FASTA: LakeTrout-Human-Cow-Contaminants-sPRG2022
REM  Precursor space matched to acquisition: 400-1000 m/z, z 2-4
REM ============================================================

"C:\DIA-NN\1.8.1\DiaNN.exe" ^
 --f "D:\2022 Multi-Species Standard Study\42\EncyclopeDIA\42_exploris480_DIA_A.mzML" ^
 --f "D:\2022 Multi-Species Standard Study\42\EncyclopeDIA\42_exploris480_DIA_B.mzML" ^
 --f "D:\2022 Multi-Species Standard Study\42\EncyclopeDIA\42_exploris480_DIA_C.mzML" ^
 --lib "D:\2022 Multi-Species Standard Study\42\DIANN_out\report-lib.predicted.speclib" ^
 --threads 6 ^
 --verbose 1 ^
 --out "D:\2022 Multi-Species Standard Study\42\DIANN_out\report.tsv" ^
 --qvalue 0.01 ^
 --matrices ^
 --gen-spec-lib ^
 --out-lib "D:\2022 Multi-Species Standard Study\42\DIANN_out\report-empirical-lib.tsv" ^
 --fasta "D:\2022 Multi-Species Standard Study\fasta\LakeTrout-Human-Cow-Contaminants-sPRG2022.fasta" ^
 --min-fr-mz 200 ^
 --max-fr-mz 1800 ^
 --cut K*,R* ^
 --missed-cleavages 1 ^
 --min-pep-len 7 ^
 --max-pep-len 30 ^
 --min-pr-mz 400 ^
 --max-pr-mz 1000 ^
 --min-pr-charge 2 ^
 --max-pr-charge 4 ^
 --unimod4 ^
 --var-mods 1 ^
 --var-mod UniMod:35,15.994915,M ^
 --reanalyse ^
 --relaxed-prot-inf ^
 --smart-profiling ^
 --peak-center ^
 --no-ifs-removal

echo.
echo ===== DIA-NN finished with exit code %ERRORLEVEL% =====
pause
