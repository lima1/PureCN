#!/bin/bash
# Smoke test of the PureCN Docker image, using only data shipped with the package.
#
#   docker run --rm -v "$PWD/.github/docker:/test:ro" IMAGE bash /test/smoke_test.sh
#
# Covers the command line scripts (IntervalFile, Coverage, NormalDB, PureCN with
# PSCBS and Dx with deconstructSigs), the GenomicsDB R bindings and, on x86_64, a
# GATK GenomicsDBImport -> PureCN round trip. GATK ships its GenomicsDB native
# library for x86_64 Linux only, so GenomicsDBImport cannot run on arm64.
set -euo pipefail
OUT=${OUT:-/tmp/smoke}; rm -rf "$OUT"; mkdir -p "$OUT"
export OUT
step() { echo; echo "===== $* ====="; }

step "0 versions"
Rscript -e 'cat(R.version.string, "\nBioconductor", as.character(BiocManager::version()),
  "\nPureCN", as.character(packageVersion("PureCN")),
  "\nPSCBS", as.character(packageVersion("PSCBS")),
  "\ngenomicsdb", as.character(packageVersion("genomicsdb")),
  "\ndeconstructSigs", as.character(packageVersion("deconstructSigs")), "\n")'
gatk --version 2>&1 | grep -E "GATK|HTSJDK"
java -version 2>&1 | head -1
java -version 2>&1 | grep -q 'version "17' || { echo "GATK needs Java 17"; exit 1; }
ls -d /opt/PureCN/PureCN.R
# PureCN needs the PSCBS fork with support for interval weights
Rscript -e 'd <- packageDescription("PSCBS"); cat("PSCBS source:", d$RemoteUrl, "\n");
  stopifnot(grepl("lima1/PSCBS/archive/add_dnacopy_weighting", d$RemoteUrl, fixed = TRUE))'
Rscript -e 'cat("PureCN source:", packageDescription("PureCN")$RemoteUrl, "\n")'

step "1 IntervalFile.R"
# toy reference: too small for off-target bins and the default reptiming bin width
Rscript $PURECN/IntervalFile.R --in-file $PURECN/ex2_intervals.bed \
  --fasta $PURECN/ex2_reference.fa --out-file $OUT/ex2_intervals.txt \
  --genome hg19 --export $OUT/ex2_optimized.bed \
  --mappability $PURECN/ex2_mappability.bigWig
test -s $OUT/ex2_intervals.txt

step "2 Coverage.R"
# toy BAM with 2 intervals: too few for the loess GC fit
Rscript $PURECN/Coverage.R --out-dir $OUT --bam $PURECN/ex1.bam \
  --intervals $PURECN/ex1_gcgene.txt --skip-gc-norm
test -s $OUT/ex1_coverage.txt.gz
Rscript $PURECN/Coverage.R --out-dir $OUT --coverage $PURECN/example_normal.txt.gz \
  --intervals $PURECN/example_intervals.txt
test -s $OUT/example_normal_loess.txt.gz

step "3 NormalDB.R (normal panel VCF)"
ls $PURECN/example_normal.txt.gz $PURECN/example_normal2.txt.gz > $OUT/normals.list
Rscript $PURECN/NormalDB.R --out-dir $OUT --coverage-files $OUT/normals.list \
  --normal-panel $PURECN/normalpanel.vcf.gz --genome hg19 --assay smoke
test -s $OUT/normalDB_smoke_hg19.rds
test -s $OUT/mapping_bias_smoke_hg19.rds

step "4 PureCN.R (PSCBS, betabin)"
mkdir -p $OUT/Sample1
Rscript $PURECN/PureCN.R --out $OUT/Sample1 --tumor $PURECN/example_tumor.txt.gz \
  --sampleid Sample1 --vcf $PURECN/example_vcf.vcf.gz \
  --normaldb $OUT/normalDB_smoke_hg19.rds --mapping-bias-file $OUT/mapping_bias_smoke_hg19.rds \
  --intervals $PURECN/example_intervals.txt --genome hg19 \
  --fun-segmentation PSCBS --model betabin --post-optimize --seed 123
Rscript -e 'r <- readRDS(file.path(Sys.getenv("OUT"), "Sample1", "Sample1.rds"));
  s <- r$results[[1]]; cat(sprintf("purity %.2f ploidy %.2f\n", s$purity, s$ploidy))'
test -s $OUT/Sample1/Sample1_genes.csv
test -s $OUT/Sample1/Sample1_variants.csv

step "5 Dx.R (deconstructSigs)"
Rscript $PURECN/Dx.R --out $OUT/Sample1/Sample1 --rds $OUT/Sample1/Sample1.rds --signatures
test -s $OUT/Sample1/Sample1_mutation_burden.csv

step "6 GenomicsDB R bindings (workspace created by GATK 4.2.5)"
mkdir -p $OUT/gdb && tar xzf $PURECN/gatk4_m2_test_pon_db.tgz -C $OUT/gdb
Rscript -e 'suppressMessages(library(PureCN));
  b <- calculateMappingBiasGatk4(file.path(Sys.getenv("OUT"), "gdb", "gatk4_m2_test_pon_db"), "hg38");
  stopifnot(identical(as.numeric(b$pon.count), c(3,3,2,6,2,6,5,6,8,1,1,1,3,2,1,1,3,3,3)));
  cat("calculateMappingBiasGatk4 OK:", length(b), "sites\n")'

if [ "$(uname -m)" = "x86_64" ]; then
  step "7 GATK GenomicsDBImport -> calculateMappingBiasGatk4 -> NormalDB.R"
  # three synthetic Mutect2-style normal VCFs (GT:AD:AF:DP) on chr1 and chr2
  Rscript -e '
    set.seed(1); out <- Sys.getenv("OUT")
    pos <- data.frame(chr = rep(c("chr1", "chr2"), each = 150),
                      pos = c(seq(1e6, by = 997, length.out = 150), seq(2e6, by = 991, length.out = 150)))
    bases <- c("A", "C", "G", "T")
    pos$ref <- sample(bases, nrow(pos), TRUE)
    pos$alt <- sapply(pos$ref, function(b) sample(setdiff(bases, b), 1))
    for (i in 1:3) {
      s <- pos[sort(sample(nrow(pos), 220)), ]
      dp <- rpois(nrow(s), 80) + 10
      ad <- rbinom(nrow(s), dp, ifelse(seq_len(nrow(s)) %% 10 == 0, 0.35, 0.5))
      f <- file.path(out, sprintf("normal%i.vcf", i))
      writeLines(c("##fileformat=VCFv4.2",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
        "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">",
        "##FORMAT=<ID=AF,Number=A,Type=Float,Description=\"Allele fractions\">",
        "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">",
        "##contig=<ID=chr1,length=249250621>", "##contig=<ID=chr2,length=243199373>",
        paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT",
                sprintf("NORMAL%i", i)), collapse = "\t"),
        sprintf("%s\t%i\t.\t%s\t%s\t.\tPASS\t.\tGT:AD:AF:DP\t0/1:%i,%i:%.3f:%i",
                s$chr, s$pos, s$ref, s$alt, dp - ad, ad, ad / dp, dp)), f)
    }'
  printf "chr1\t1\t2000000\nchr2\t1\t3000000\n" > $OUT/gdb_regions.bed
  ARGS=""
  for i in 1 2 3; do
    gatk IndexFeatureFile -I $OUT/normal$i.vcf > $OUT/index$i.log 2>&1
    ARGS="$ARGS -V $OUT/normal$i.vcf"
  done
  gatk GenomicsDBImport -L $OUT/gdb_regions.bed $ARGS \
    --genomicsdb-workspace-path $OUT/pon_db > $OUT/gdbimport.log 2>&1 \
    || { tail -40 $OUT/gdbimport.log; exit 1; }
  Rscript -e 'suppressMessages(library(PureCN));
    b <- calculateMappingBiasGatk4(file.path(Sys.getenv("OUT"), "pon_db"), "hg19");
    print(table(pon.count = b$pon.count));
    stopifnot(length(b) > 250, max(b$pon.count) == 3)
    cat("calculateMappingBiasGatk4 on new GATK workspace OK:", length(b), "sites\n")'
  mkdir -p $OUT/gdbdb
  Rscript $PURECN/NormalDB.R --out-dir $OUT/gdbdb --coverage-files $OUT/normals.list \
    --normal-panel $OUT/pon_db --genome hg19 --assay smoke
  test -s $OUT/gdbdb/mapping_bias_smoke_hg19.rds
else
  step "7 skipped: GATK GenomicsDBImport needs x86_64 ($(uname -m))"
fi

step "ALL STEPS PASSED"
