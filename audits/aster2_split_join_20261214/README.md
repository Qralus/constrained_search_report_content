# Original and divide-and-conquer pilot

The paired original and divide-and-conquer candidates in [test02](test02/) provide the historical control for S13 and S14. Each subdirectory contains input metadata, raw output and summary records. The large case uses the supplied 100-tree subset. Source paths in input.json are relative to the package root.

The [pilot](pilot.cpp) accepts a scoring mode, input, replicate count and block size limit. Compile against aster2/src with GCC in C++20 mode. The fixed-pool [replay](replay.cpp) scores previously generated candidates. The source and data are retained separately from the production ASTER-PS implementation.
