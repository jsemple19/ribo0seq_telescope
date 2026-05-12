# ribo0seq_telescope

Scripts to run [telescope]("https://github.com/mlbendall/telescope/tree/main") repeat alignments. 

See: "Bendall, Matthew L., Miguel de Mulder, Luis Pedro Iñiguez, Aarón Lecanda-Sánchez, Marcos Pérez-Losada, Mario A. Ostrowski, R. Brad Jones, et al. 2019. Telescope: Characterization of the Retrotranscriptome by Accurate Estimation of Transposable Element Expression. PLoS Computational Biology 15 (9): e1006453."


Note: Telescope starts from bam files, so need to do alignments before. Can use nf-core pipeline for that.

## gtf format

note:
--attribute flag gives error with transcript_id, but i renamed the repeat gene_id with unique names (same as transcipt id) and then it worked.

code for that in makeBamlist.R
