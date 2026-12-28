# Upstream inputs

The repository includes converted numerical reference tables. To rebuild the CAD models or reconvert experimental tables, run these commands at the project root. Original downloads remain outside Git. The fetcher checks each file against [SHA256SUMS](SHA256SUMS) and refuses to overwrite an existing, different input.

| Command | Files |
| --- | --- |
| `python3 tools/fetch_data.py crm` | NASA [wing/body and zero-incidence horizontal tail](https://commonresearchmodel.larc.nasa.gov/geometry/iges-files/) IGES archives for DPW4, about 25 MiB total |
| `python3 tools/fetch_data.py m6` | [ONERA M6 sharp trailing edge](https://tmbwg.github.io/turbmodels/onerawingnumerics_val.html) IGES |
| `python3 tools/fetch_data.py references` | [NACA 0012](https://tmbwg.github.io/turbmodels/naca0012_val.html), [ONERA M6](https://tmbwg.github.io/turbmodels/onerawingnumerics_val.html) and [RAE 2822](https://www.grc.nasa.gov/www/wind/valid/raetaf/raetaf.html) source tables |
| `python3 tools/fetch_data.py all --verify` | Offline verification after fetching all groups |

Use the URLs printed by the script if a network requires manual retrieval. Preserve the file names in the manifest. Source archives can change at their hosts. Investigate a changed digest before using a replacement. See [data sources](../README.md) for measurement conditions and limitations.
