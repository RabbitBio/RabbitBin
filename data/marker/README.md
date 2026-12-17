# RabbitBin Merge Constraints 0.2.0 Compact

RabbitBin selected 54 profiles from [JCVI TIGRFAMs 15.0](https://ftp.ncbi.nlm.nih.gov/hmm/TIGRFAMs/release_15.0/TIGRFAMs_15.0_HMM.LIB.gz)
using bacterial reference assemblies. The profiles retain the original
parameters and trusted cutoffs. RabbitBin groups the accessions into 49
marker groups and assigns the group IDs.

* `markers.gz` contains the selected profile HMMs.
* `marker.py` maps accessions to groups. RabbitBin reads it as text.

A group can occur more than once in one genome. A repeat across contigs
blocks label moves, merges and recruitment that would place these contigs in
the same bin. The panel is unsuitable for estimating genome completeness.

The reference data and grouping are distributed under CC BY-SA 4.0.
Rights to TIGRFAMs transferred from JCVI to NCBI in 2018. See the
[upstream terms and four required citations](LICENSE).

CMake and RabbitBin verify both files by SHA-256.
