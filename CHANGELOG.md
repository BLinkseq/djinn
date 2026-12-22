## New
- `djinn sam count` has a new toggle `-t`/`--table` that will output barcode counts _per contig_

## Fixes
- Some 10X paths in `djinn fq` weren't outputting files, and they are now
- 10X loops occassionally de-synced R1s and R2s when R1 was invalid
- barcode counts now properly reject non-primary reads, like the docs promised it would

## Internal
- small optimizations for various internal functions that run thousands of times to reduce allocations
