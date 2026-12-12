# Bundled HMMER source

`pyhmmer-0.12.3.tar.gz` is the unmodified [upstream source distribution](https://pypi.org/project/pyhmmer/0.12.3/#files).
The source archive includes PyHMMER's MIT license and the separate HMMER
and Easel licenses. RabbitBin compiles only the two C libraries. The
[build recipe](../src/marker/CMakeLists.txt) verifies the distribution,
applies the [score-only changes](../scripts/marker/hmm_scores.patch) and
installs the notices. The archive allows an offline build with system
dependencies. Removing it enables a verified source download at configure time.
