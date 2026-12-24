@echo off
REM Group 07A. Settings from the July site 42 run_diann.bat.
"D:\sprg2022_diann\tools\DIA-NN-1.8.1\DiaNN.exe" ^
 --f "D:\sprg2022_diann\mzml\07\007_qehf_DIA_A_R1.mzML" ^
 --f "D:\sprg2022_diann\mzml\07\007_qehf_DIA_A_R2.mzML" ^
 --f "D:\sprg2022_diann\mzml\07\007_qehf_DIA_B_R1.mzML" ^
 --f "D:\sprg2022_diann\mzml\07\007_qehf_DIA_B_R2.mzML" ^
 --f "D:\sprg2022_diann\mzml\07\007_qehf_DIA_C_R1.mzML" ^
 --f "D:\sprg2022_diann\mzml\07\007_qehf_DIA_C_R2.mzML" ^
 --lib "D:\sprg2022_diann\library\report-lib.predicted.speclib" ^
 --threads 16 ^
 --temp "D:\sprg2022_diann\results\07A" ^
 --verbose 1 ^
 --out "D:\sprg2022_diann\results\07A\report.tsv" ^
 --qvalue 0.01 ^
 --matrices ^
 --gen-spec-lib ^
 --out-lib "D:\sprg2022_diann\results\07A\report-empirical-lib.tsv" ^
 --fasta "D:\sprg2022_diann\LakeTrout-Human-Cow-Contaminants-sPRG2022.fasta" ^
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
exit /b %ERRORLEVEL%
