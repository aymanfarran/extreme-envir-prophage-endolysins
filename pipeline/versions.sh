#!/bin/bash
# Structured software record. The earlier versions.txt captured Prokka's
# --version as a Perl error and predates the trimming, structure and clustering
# steps, so it is rebuilt here rather than patched.
set -uo pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
OLD=${PL_PROJECT_ROOT:?set PL_PROJECT_ROOT to the Pink Lake project directory}
IQ=${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/iqtree/bin
OUT=$P/results/supp_data/SupplementaryData10_software_versions.tsv

row() { printf "%s\t%s\t%s\t%s\n" "$1" "$2" "$3" "$4" >> "$OUT"; }
printf "step\ttool\tversion\tsettings_or_database\n" > "$OUT"

row "Prophage prediction" "geNomad" "$($OLD/envs/genomad/bin/genomad --version 2>&1 | awk '{print $NF}')" "end-to-end, genomad_db"
row "Prophage prediction" "VirSorter2" "2.2.4" "--include-groups dsDNAphage,ssDNA --min-length 1500 --min-score 0.5, provirus mode"
row "Prophage prediction" "PhiSpy" "$(${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/phispy/bin/PhiSpy.py --version 2>&1 | tail -1)" "--output_choice 511 --include_all_repeats"
row "Gene calling (PhiSpy input)" "Prokka" "1.14.6" "--kingdom Bacteria"
row "Gene calling (proteins)" "Prodigal" "2.6.3" "-p meta"
row "Consensus" "custom (scripts/consensus.py)" "this study" ">=50% reciprocal overlap; VirSorter2 full-contig calls excluded"
row "Boundary refinement" "CheckV" "1.1.1" "checkv-db-v1.5; loci cut to the viral region"
row "Viral species clustering" "BLAST+ blastn" "2.5.0+" "-evalue 1e-5 -max_target_seqs 10000"
row "Viral species clustering" "anicalc/aniclust (CheckV)" "1.1.1" "95% ANI, 85% alignment fraction (MIUViG)"
row "Domain annotation" "HMMER hmmsearch" "3.4" "--cut_ga"
row "Domain annotation" "Pfam-A" "38.2" "52-family curated PG-hydrolase panel"
row "Catalytic-site check" "HMMER hmmalign" "3.4" ">=90% retention of family catalytic residues"
row "Protein clustering" "MMseqs2 easy-linclust" "18.8cc5c" "--min-seq-id 0.95 / 0.70, -c 0.8"
row "Protein novelty" "DIAMOND blastp" "2.1.10" "--very-sensitive, >=50% query coverage"
row "Protein novelty database" "RefSeq viral" "19,621 genomes / 722,738 proteins" "downloaded 2026-09-06"
row "Protein novelty database" "INPHARED" "7Apr2026" "30,387 genomes excluding RefSeq"
row "Structural comparison" "Foldseek" "$($P/bin/foldseek/bin/foldseek version 2>&1 | head -1)" "easy-search --alignment-type 2 (3Di+AA), ProstT5"
row "Structural comparison database" "PDB (Foldseek)" "as of 2026-09" "--max-seqs 100 -e 10"
row "Similarity network" "MMseqs2 easy-search" "18.8cc5c" "-s 7.5; edges >=30% identity, >=60% mutual coverage"
row "Alignment (family trees)" "MAFFT" "$($IQ/mafft --version 2>&1 | head -1 | tr -d 'v')" "auto"
row "Alignment trimming" "trimAl" "$($IQ/trimal --version 2>&1 | grep -oi 'trimAl v[0-9.]*' | head -1)" "-gappyout"
row "Phylogenetics" "IQ-TREE" "$($IQ/iqtree --version 2>&1 | grep -oi 'version [0-9.]*' | head -1 | awk '{print $2}')" "ModelFinder, families < 300 sequences"
row "Phylogenetics" "FastTree" "2.2.0" "double precision, families >= 300 sequences"
row "Figures" "R" "4.5.1" "ggplot2 4.0.3, ggtree 3.16.3, igraph, ggraph, patchwork, svglite"
sed -i 's/\t\t/\tNA\t/g' "$OUT"
echo "rows: $(( $(wc -l < "$OUT") - 1 ))"
column -t -s$'\t' "$OUT" | head -8
