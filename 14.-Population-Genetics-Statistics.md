
> We used [ANGSD--v0.931](http://www.popgen.dk/angsd/index.php/ANGSD) together with the [`GetsThetaSummaries.R`](https://github.com/g-pacheco/PigeonBreedsGenomics/blob/main/PBG--Pipeline/PBG--Scripts/GetsThetaSummaries.R) to calculate several population genetics statistics (Nucleotide Diversity, Watson's Theta and Tajima's D).

##### Creates ancestral sequence:
 
```
xsbatch -c 12 --mem-per-cpu 2048 -J PBGP_AllSites --time 5-00 --force -- angsd -nThreads 12 -i ~/data/Pigeons/Analysis/PaleoMix_Re-Sequencing/Crupestris_01-WGS.RockDove_DoveTail_ReRun.realigned.bam -ref ~/data/Pigeons/Reference/DanishTumbler_Dovetail_ReRun.fasta -rf ~/data/Pigeons/Reference/DanishTumbler_Dovetail_ReRun_ChrGreater1kb.id -doFasta 1 -doCounts 1 -explode 1 -rmTrans 0 -seed 433 -remove_bads 1 -uniqueOnly 1 -baq 1 -C 50 -minMapQ 30 -minQ 20 -out ~/data/Pigeons/PBGP/PBGP--Analyses/PBGP--PopGenStats/Crupestris_01-WGS.RockDove_DoveTail_ReRun.realigned.Ancestral
```

##### Indexes the `.fasta` file produced above:

```
samtools faidx Crupestris_01-WGS.RockDove_DoveTail_ReRun.realigned.Ancestral.fa.gz
```

##### Gets lists of samples:

```
POP=("Archangel" "BirminghamRoller" "ChineseOwl" "EnglishCarrier" "EnglishTrumpeter" "Fantail" "IndianFantail" "HelmetMediumFacedCrested" "OrientalRoller" "RacingHomer" "Starling" "WestofEnglandTumbler")

for query in ${POP[*]}
do

    find ~/data/Pigeons/Analysis/PaleoMix_GBS/*.bam ~/data/Pigeons/Analysis/PaleoMix_Re-Sequencing/*.bam | grep -f ~/data/Pigeons/Analysis/Lists/ALL_Re-Seqed-GBSBreedPlates--Article.list | grep -v -f ~/data/Pigeons/PBGP/PBGP--Analyses/Lists/PBGP--BadSamples--Article--Ultra.list | grep -v -f ~/data/Pigeons/PBGP/PBGP--Analyses/Lists/PBGP--NoCrupestris--Article.list | grep -v -f ~/data/Pigeons/PBGP/PBGP--Analyses/Lists/PBGP--GBS_Pairs--Article.list | grep ${query} > ~/data/Pigeons/PBGP/PBGP--Analyses/Lists/PBGP--GoodSamples_WithWGSs_NoCrupestris_${query}-DoSaf--Article--Ultra.list
    
done
```

##### Runs ANGSD under `-doSaf`:

```
for query in Archangel BirminghamRoller ChineseOwl EnglishCarrier EnglishTrumpeter Fantail IndianFantail HelmetMediumFacedCrested OrientalRoller RacingHomer Starling WestofEnglandTumbler

do
        N_IND=`cat ~/data/Pigeons/PBGP/PBGP--Analyses/Lists/PBGP--GoodSamples_WithWGSs_NoCrupestris_${query}-DoSaf--Article--Ultra.list | wc -l`

        echo /groups/hologenomics/fgvieira/scripts/wrapper_angsd.sh -debug 2 -nThreads 12 -ref ~/data/Pigeons/Reference/DanishTumbler_Dovetail_ReRun.fasta -anc ~/data/Pigeons/PBGP/PBGP--Analyses/PBGP--PopGenStats/Crupestris_01-WGS.RockDove_DoveTail_ReRun.realigned.Ancestral.fa.gz -bam ~/data/Pigeons/PBGP/PBGP--Analyses/Lists/PBGP--GoodSamples_WithWGSs_NoCrupestris_${query}-DoSaf--Article--Ultra.list -sites ~/data/Pigeons/Reference/PBGP_FinalRun.EcoT22I_Extended_Merged_RemovedPossibleParalogs-g800--Article--Ultra.pos -rf ~/data/Pigeons/Reference/DanishTumbler_Dovetail_ReRun_ChrGreater1kb.id -remove_bads 1 -uniqueOnly 1 -baq 1 -C 50 -minMapQ 30 -minQ 20 -doCounts 1 -GL 1 -doGlf 2 -doMajorMinor 1 -doMaf 1 -doPost 2 -doSaf 1 -postCutoff 0.95 -doGeno 3 -doPlink 2 -geno_minDepth 3 -dumpCounts 2 -doHaploCall 1 -doVcf 1 -minInd $((N_IND*95/100)) -setMaxDepth $((N_IND*275)) -out ~/data/Pigeons/PBGP/PBGP--Analyses/PBGP--ANGSDRuns/PBGP--GoodSamples_WithWGSs_NoCrupestris_${query}-DoSaf-WithWrapper--Article--Ultra
done | xsbatch -c 12 --mem-per-cpu 4024 -J doSaf -R --max-array-jobs 12 --time 3-00 --
```

##### To run realSFS:

```
for query in Archangel BirminghamRoller ChineseOwl EnglishCarrier EnglishTrumpeter Fantail IndianFantail HelmetMediumFacedCrested OrientalRoller RacingHomer Starling WestofEnglandTumbler

do
    realSFS -P 10 ~/data/Pigeons/PBGP/PBGP--Analyses/PBGP--ANGSDRuns/PBGP--GoodSamples_WithWGSs_NoCrupestris_${query}-DoSaf-WithWrapper--Article--Ultra.saf.idx > ~/data/Pigeons/PBGP/PBGP--Analyses/PBGP--ANGSDRuns/PBGP--GoodSamples_WithWGSs_NoCrupestris_${query}-DoSaf-WithWrapper--Article--Ultra.sfs
    
done
```

##### Runs ANGSD under `-doThetas`:

```
for query in Archangel BirminghamRoller ChineseOwl EnglishCarrier EnglishTrumpeter Fantail IndianFantail HelmetMediumFacedCrested OrientalRoller RacingHomer Starling WestofEnglandTumbler

for query in RacingHomer

do
        N_IND=`cat ~/data/Pigeons/PBGP/PBGP--Analyses/Lists/PBGP--GoodSamples_WithWGSs_NoCrupestris_${query}-DoSaf--Article--Ultra.list | wc -l`

echo angsd -nThreads 2 -ref ~/data/Pigeons/Reference/DanishTumbler_Dovetail_ReRun.fasta -bam ~/data/Pigeons/PBGP/PBGP--Analyses/Lists/PBGP--GoodSamples_WithWGSs_NoCrupestris_${query}-DoSaf--Article--Ultra.list -sites ~/data/Pigeons/Reference/PBGP_FinalRun.EcoT22I_Extended_Merged_RemovedPossibleParalogs-g800--Article--Ultra.pos -rf ~/data/Pigeons/Reference/DanishTumbler_Dovetail_ReRun_ChrGreater1kb.id -pest ~/data/Pigeons/PBGP/PBGP--Analyses/PBGP--ANGSDRuns/PBGP--GoodSamples_WithWGSs_NoCrupestris_${query}-DoSaf-WithWrapper--Article--Ultra.sfs -anc ~/data/Pigeons/PBGP/PBGP--Analyses/PBGP--PopGenStats/Crupestris_01-WGS.RockDove_DoveTail_ReRun.realigned.Ancestral.fa.gz -remove_bads 1 -uniqueOnly 1 -baq 1 -C 50 -minMapQ 30 -minQ 20 -postCutoff 0.95 -doGlf 2 -doGeno 3 -geno_minDepth 3 -doPost 2 -doThetas 1 -doSaf 1 -doCounts 1 -doMajorMinor 1 -doMaf 1 -GL 1 -minInd $((N_IND*95/100)) -setMaxDepth $((N_IND*275)) -out ~/data/Pigeons/PBGP/PBGP--Analyses/PBGP--ANGSDRuns/PBGP--GoodSamples_WithWGSs_NoCrupestris_${query}-DoSaf-WithWrapper-DoThetas-NoWrapper--Article--Ultra
done | xsbatch -c 2 --mem-per-cpu 10024 -J AllThetas -R --max-array-jobs 1 --time 5-00 --

```

##### Gets summary of Thetas:

```
for query in Archangel BirminghamRoller ChineseOwl EnglishCarrier EnglishTrumpeter Fantail HelmetMediumFacedCrested IndianFantail OrientalRoller RacingHomer Starling WestofEnglandTumbler
do
    N_IND=`cat ~/data/Pigeons/PBGP/PBGP--Analyses/Lists/PBGP--GoodSamples_WithWGSs_NoCrupestris_${query}-DoSaf--Article--Ultra.list | wc -l`

    thetaStat print ~/data/Pigeons/PBGP/PBGP--Analyses/PBGP--ANGSDRuns/PBGP--GoodSamples_WithWGSs_NoCrupestris_${query}-DoSaf-WithWrapper-DoThetas-NoWrapper--Article--Ultra.thetas.idx > ~/data/Pigeons/PBGP/PBGP--Analyses/PBGP--ANGSDRuns/PBGP--GoodSamples_WithWGSs_NoCrupestris_${query}-DoSaf-WithWrapper-DoThetas-NoWrapper--Article—Ultra.thetas.Print
done
```

##### Performs final calculations:

```
for query in Archangel BirminghamRoller ChineseOwl EnglishCarrier EnglishTrumpeter Fantail HelmetMediumFacedCrested IndianFantail OrientalRoller RacingHomer Starling WestofEnglandTumbler
do

    Rscript --vanilla --slave ~/data/Pigeons/FPGP/FPGP--Analyses/FPGP--ANGSDRuns/FPGP--ToGetThetaSummaryFile.R ~/data/Pigeons/PBGP/PBGP--Analyses/PBGP--ANGSDRuns/PBGP--GoodSamples_WithWGSs_NoCrupestris_${query}-DoSaf-WithWrapper-DoThetas-NoWrapper--Article—Ultra.thetas.Print $N_IND $query
done > ~/data/Pigeons/PBGP/PBGP--Analyses/PBGP--ANGSDRuns/PBGP--GoodSamples_WithWGSs_NoCrupestris-DoSaf-WithWrapper-DoThetas-NoWrapper--Article—Ultra.PopGenSummary.txt
```
***
