## New
- nothing

## Changed
The threading model for `djinn fq` has changed (improved). Any threads requested (threads-1) are now used for parallel BGZF fastq
writes.
- this enforces all FASTQ output to be BGZF compressed (at level 4)

## Internal
- `fastq.FastqWriter` now significantly simplified to take advantage of `xopen.Wopen()` for threaded writes and compression level control 
- convenience function `fastq.OpenFqBgzfWriter` to have consistent (and less verbose) FASTQ file opening for writes
