# Marker reference data

The unmodified [MetaCAT reference files](https://github.com/liu-congcong/MetaCAT/tree/5de573fbce0a6549010b07002e278620a7da22b9/MetaCAT)
come from commit `5de573fbce0a6549010b07002e278620a7da22b9`. The upstream
repository includes the [GNU General Public License v3](LICENSE).
These files retain their upstream terms separately from the RabbitBin code.

* `markers.gz` contains 131 HMM profiles with curated score cutoffs.
* `marker.py` maps their accessions to 120 marker groups. RabbitBin reads
  the mapping as text and never executes the file.

The CMake build verifies both SHA-256 digests before installation. Neither
file contains assignments for a particular assembly.
