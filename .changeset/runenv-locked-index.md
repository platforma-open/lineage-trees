---
'@platforma-open/milaboratories.lineage-trees.immcantation': patch
'@platforma-open/milaboratories.lineage-trees.block': patch
---

Run without Docker on backends that have no build tools. Run environment 0.1.3 lists only the locked R package versions in its offline repo, so restoring it links every package from its cache instead of upgrading alakazam and compiling it, which failed without `make`.
