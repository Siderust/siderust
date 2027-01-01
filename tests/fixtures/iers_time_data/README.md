# IERS time data excerpt

A `tempoch` runtime bundle for `tests/eop_partial_samples.rs`.

The files come from `src/time/eop/raw` in `siderust-archive` 0.3.2, fetched on
2026-12-28. `finals2000A.all` keeps only the unmodified rows for MJD 61396 to
61500 (2026-12-22 to 2027-04-05), and its checksum in
`time_data.provenance.toml` covers that excerpt. The other files are unchanged.

The excerpt contains observed rows, predicted rows without LOD, and rows
without dX and dY (after MJD 61475).
