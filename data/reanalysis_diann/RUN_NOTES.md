# Run notes, DIA-NN 1.8.1 reanalysis

- 2026-12-23, site 03: converted WITH demultiplexing (overlap_only, 10 ppm). The first plan had none. The window check (first 1500 spectra, all 3 runs) found staggered windows: 20 m/z wide, offset by 10 m/z in every second cycle. See windows_check\summary.txt.
- 2026-12-23, all groups: 16 threads. A group that the RAM guard stops gets one retry with 6 threads, in results\<group>_t6.
- 2026-12-23, site 04 run A (unpatched download): stopped by the RAM guard three times at 16 threads (July settings; low-RAM options; low-RAM options with 15 ppm fixed).
## Site 14 conversion failed once, then ran again (2026-12-23 and 2026-12-24)

- The first conversion stopped at about 23:48 on 2026-12-23. The completeness check in `scripts\convert_site.ps1` used a 32-bit number and could not handle an mzML file larger than 2.1 GB (2,378,336,882 bytes).
- The check now uses a 64-bit number. The msconvert settings did not change. The corrected check accepts the file that was already written, so that file is kept.
- Site 14 runs after the other Thermo sites, in `scripts\stage3_site14_then_timstof_test.ps1`.

## Site 07, long gradient: low free RAM (2026-12-24)

- The search ended normally (exit 0, not stopped by the guard). The lowest free RAM was 1.0 GB, close to the guard limit (below 1 GB for 2 minutes).