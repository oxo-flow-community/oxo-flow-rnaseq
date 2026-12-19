# STAR index

The workflow builds the STAR index into `results/reference/star_index`
via `prepare_genome::star_index` from the configured `fasta`/`gtf`
(processed reference artifacts) when `config.star_index` is empty. To use
a pre-built index instead, point `config.star_index` at a directory
containing `SA`, `SAindex`, `genomeParameters.txt`, etc.; the builder
validates `SAindex` and stages it via symlink. This fixture directory is
only a placeholder marker and is not required by the default config.
