# keep settings, plus only the supplement peptides and their protein headers
!seen && !/<(protein|peptide_list|protein_group)[ >]/ {print; next}
{seen=1}
/^  <(protein|peptide_list|protein_group)[ >]/ {hdr=$0; inhdr=1; wrote=0; next}
/^    <peptide / {inhdr=0; keep=($0 ~ / sequence="(QVFLSTR|ATGYPLAFIAAK|IALGIPLPEIK|AMLSTGFK[IL]PQK|YLYEIAR|KVPQVSTPTLVEVSR|LVNE[VL]TEFAK)"/); if(keep&&!wrote){print hdr; wrote=1}}
inhdr {hdr=hdr "\n" $0; next}
/^  <\/(protein|peptide_list|protein_group)>/ {if(wrote)print; wrote=0; keep=0; next}
/^<\/srm_settings>/ {print; next}
keep {print}
/^    <\/peptide>/ {keep=0}
