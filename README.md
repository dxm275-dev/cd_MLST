# Corynebacterium MLST

Scripts and pipeline wrappers for Multi-Locus Sequence Typing (MLST) of *C. diphtheriae* and *C. ulcerans* isolates from trimmed Illumina sequence reads using tools:  

1. [stringMLST](http://jordan.biology.gatech.edu/page/software/stringmlst/index.html)  
2. [SRST2](https://github.com/katholt/srst2)  


## 1. Multi-Locus Sequence Typing
`./src/mlst.cdiph.sh`  

```
Usage: ./src/mlst.cdiph.sh --input --outdir --hpc

Parameters
   --input|-i           Input trimmed Illumina reads, ideally with filenames 'name_rundate_index_L001.trimmed.[12].fastq.gz'
                        can be provided either as:

                        [1] File with 1-column list of full file paths
                        [2] Full path to directory containing paired read files

                        The reads must be in FastQ format, and can be compressed as *fastq.gz.

   --outdir|-o          Path to the new output directory of results files.
   --hpc|-c             HPC cluster (Aspen|Rosalind)

Options
   --cleanup|-k         Cleanup large intermediate files from output directory.
   --force|-f           Ignore warnings and write to existing output directory, possibly overwriting existing results.
   --monitor|-m         Monitor array job submission progress on the cluster.
   --select|-s          Select subset of reads from '--input' matching a given string pattern (e.g. '20220612').
   --help|-h            This helpful message.

```

## 2. Summarize results
`./src/Cd-MLST.summarize.pl`  

Combine and summarize Corynebacterium MLST results output from 'mlst.cdiph.sh'.  
```
Usage: ./src/Cd-MLST.summarize.pl -dir -out

[mandatory]
   -dir	<dir>    Directory of results from 'mlst.cdiph.sh'.
   -out	<name>   Filename of output summary.

[optional]
   -minor   <float>  Minor allele frequency threshold (default = 0.1)
   -force            Force overwrite existing output file.
   -ignore           Ignore incomplete results and include only samples with SRST2 and stringMLST results in output summary.
   -subset  <string> Only include results for sample names matching a given string pattern.
   -outdir  <dir>    Specify output filepath (Default = '\$dir/results_summary/')

```
### Output
Combined output table summarizing MLST results from SRST2 and stringMLST, for example:  
```
Sample                   ST  atpA  dnaE  dnaK  fusA  leuA  odhA  rpoB  mismatches  uncertainty  depth_avg   maxMAF  depth_min   minor_AF   stringMLST_check  stringMLST_diff
PC0125_20220930_S1_L001  24  2     4     15    6     7     8     9     0           -            199.50      0.0255  121.69      NA          Pass              NA
PC0183_20220930_S2_L001  32  3     1     18    4     13    3     5     0           -            127.79      0.0353  96.64       dnaK:0.25   Pass              NA
PC0191_20220930_S3_L001  NF  21    7     21    12    35    12    11    0           -            127.01      0.0484  105.10      NA          Pass              NA
PC0659_20220930_S4_L001  63  5     6     7     1     3     5     8     0           -            160.79      0.0455  120.08      NA          Pass              NA
PC0638_20180416_S20_L001 169* 6    7     10*   12    9     7     11    dnaK_10/1snp -           54.89       0.0882  37.84       dnaK:1.00   Fail              dnaK10


```
With column contents:
|Header |Description |
|-----|-----|
|Sample|Sample sequencing readid|
|ST|Sequence Type determined by SRST2 or NF = 'not found' (SRST2)|
|atpA|atpA allele assigned by SRST2|
|dnaE|dnaE allele assigned by SRST2|
|dnaK|dnaK allele assigned by SRST2|
|fusA|fusA allele assigned by SRST2|
|leuA|leuA allele assigned by SRST2|
|odhA|odhA allele assigned by SRST2|
|rpoB|rpoB allele assigned by SRST2|
|mismatches|Details mismatches against the top scoring allele (SRST2)|
|uncertainty|Details parts of top scoring alleles if depth too low to give confident results (SRST2)|
|depth_avg|Mean read depth across the length of top scoring alleles (SRST2)|
|maxMAF|Highest minor allele frequency (SRST2)|
|depth_min|Minimum read depth across the length of top scoring alleles (SRST2)|
|minor_AF|List of loci with total minor allele frequency above threshold (SRST2)|
|stringMLST_check|Concordance between SRST2 and stringMLST results [Pass\|Fail]|
|stringMLST_diff|List of discrepant stringMLST allele calls or NA = 'not applicable'|

More detailed description of outputs from SRST2 are available at: https://github.com/katholt/srst2#output-files.

## 3. Novel allele/profile submission


# Training
The following steps demonstrate the basic use of scripts in this repository.  

1. Using Biolinux, confirm your access to the PDL Group Working Area (GWA):  
    ```bash
    ls /path/to/GWA/

    ```

1. Using Biolinux, clone the `cd-MLST` repo from GitLab into your home directory or a sub-directory:  
    ```bash
    cd ~/
    git clone git@git.biotech.cdc.gov:mvpdb_pdl/cd-MLST.git
    ```
    **OR** *If you have previously cloned the repo,* confirm that your local copy is up-to-date and on the master branch:
    ```bash
    cd ~/path-to-your-local/cd-MLST/
    git checkout master
    git pull
    git status
    ```
      

    Should return message:  
    
    ```bash
    On branch master
    Your branch is up-to-date with 'origin/master'.
    ```
1. Switch your SSH client connection to the Rosalind login node (`rosalind.biotech.cdc.gov`).

1. Start an interactive job and enter your CDC password when prompted:
    ```bash
    qlogin
    ```

1. Go to the directory holding your local copy of the repo:
    ```bash
    cd ~/path-to-your-local/cd-MLST/
    ```

1. Read the documentation for `mlst.cdiph.sh` which performs MLST allele calling on the Apsen HPC:  
    ```bash
    ./src/mlst.cdiph.sh
    ```

1. Run the script with a test set of read files provided with this repo:  
    ```bash
    ./src/mlst.cdiph.sh  \
    --input ./Cd-mlst-test.list \
    --outdir ./mytestrun \
    --hpc rosalind \
    --cleanup;
    
    ```

1. Monitor your jobs running on the HPC:
    ```bash
    qstat
    ```

1. When all jobs have completed, read the documentation for `./src/Cd-MLST.summarize.pl` which summarizes the MLST allele calling results:  
    ```bash
    ./src/Cd-MLST.summarize.pl
    ```

1. Combine the the MLST results into a single output file for review:  
   ```bash
   ./src/Cd-MLST.summarize.pl \
   -dir ./mytestrun \
   -out summary.tsv;
   ```

1. Inspect the results:
   ```bash
   cat ./mytestrun/results_summary/summary.tsv;
   ```

1. Stop your interactive job:
    ```bash
    exit
    ```

## 4. Updating Allele Databases for Runs:

1. You will first recieve an email from the PDL team about a new version of the allele databases.  The new version will be saved under this main directory:  /scicomp/groups-pure/PDL/CdMLST/YYYYMMDD

Under that directory, find the rundate given to you (eg: 20260420). The main working directory for this will be /scicomp/groups-pure/PDL/CdMLST/20260420

2. Inside of the rundate directory (20260420 in this case), you will find the following files:

Allele Profile File
```
CdMLST-260420.txt
```
and

Individual Corynbacterium Fasta files

```
corynebacterium_atpA.fas
corynebacterium_dnaE.fas
corynebacterium_dnaK.fas
corynebacterium_fusA.fas
corynebacterium_leuA.fas
corynebacterium_odhA.fas
corynebacterium_rpoB.fas
```

These will need to be modified and used to create the files that will be needed to run the PDL pipeline of stringMLST and SRST2 with the updated allele database.

We will start by creating: 
```
corynebacterium_profile.txt
```

```bash
cp CdMLST-260420.txt corynebacterium_profile.txt
```
and then by making .tfa files out of each of the .fas files.

Ex: 

```bash
cp corynebacterium_atpA.fas corynebacterium_atpA.tfa
```

3. Updating the stringMLST component

A.) Create the config file that stringMLST needs to make the new allele database.  Here, that file is called:  corynebacterium_config.txt.  

The format of the file is below in the example:

With column contents:
|Target Gene Name/Profile |File Location |
|-----|-----|
[loci]
|atpA|    /path-to-new-coryne-allele-tfa-files/YYYYMMDD/corynebacterium_atpA.tfa|
|dnaE|    /path-to-new-coryne-allele-tfa-files/YYYYMMDD/corynebacterium_dnaE.tfa|
|dnaK|    /path-to-new-coryne-allele-tfa-files/YYYYMMDD/corynebacterium_dnaK.tfa|
|fusA|    /path-to-new-coryne-allele-tfa-files/YYYYMMDD/corynebacterium_fusA.tfa|
|odhA|    /path-to-new-coryne-allele-tfa-files/YYYYMMDD/corynebacterium_odhA.tfa|
|rpoB|    /path-to-new-coryne-allele-tfa-files/YYYYMMDD/corynebacterium_rpoB.tfa|
|leuA|    /path-to-new-coryne-allele-tfa-files/YYYYMMDD/corynebacterium_leuA.tfa|
[profile]
|profile| /path-to-new-coryne-allele-tfa-files/YYYYMMDD/corynebacterium_profile.txt|

After the config file corynebacterium_profile.txt is created, you will use it to generate the allele database file, which will be used downstream in the stringMLST pipeline.  The -k is for 35 k-mers and the -P is for the Pathway and basename that the output file will be saved as:

```bash
module load stringmlst/0.6.3

stringMLST.py --buildDB --config corynebacterium_config.txt -k 35 -P corynebacterium_35
```

When the database is built, you should have output files called: 

```
corynebacterium_35.log
corynebacterium_35.txt
corynebacterium_35_profile.txt
corynebacterium_35_weight.txt
```

Then you'll do:

```bash
cp corynebacterium_35_weight.txt corynebacterium_weight.txt
```

To get the last file you'll need.

4. Updating the SRST2 component

To update the SRST2 component, you will need to rename and remake the following files:

The allele profiles file

```bash
cp CdMLST-260420.txt profiles_csv
```

and then you will also need to make the updated reference genome file: 
```
Corynebacterium_diphtheriae.fasta
```

```bash
cat corynebacterium_atpA.tfa \
    corynebacterium_dnaE.tfa \
    corynebacterium_dnaK.tfa \
    corynebacterium_fusA.tfa \
    corynebacterium_leuA.tfa \
    corynebacterium_odhA.tfa \
    corynebacterium_rpoB.tfa > Corynebacterium_diphtheriae.fasta
```
5. Updating the script

A.) Versioning control:

First, go to gitlab where the repository for the cd-mlst is kept: https://git.biotech.cdc.gov/mvpdb_pdl/cd-MLST

Then, navigate to the master branch and make a new branch.  Suggested name: Updated_alleles_YYYYMMDD 
(where YYYYMMDD is the date of the latest update done to the allele database)

Then, on the linux command line, navigate to where your repository, and go to the src section where mlst.cdiph.sh is kept.

Then, on the command line type:  

```bash 
git pull
```

This will pull down the lastest version of the master branch and ensure that everything is updated.
It will also pull down your newly created Updated_alleles_YYYYMMDD Branch.

Finally, you will navigate to inside of the newly created branch:

```bash 
git checkout Updated_alleles_YYYYMMDD
```

B.) stringMLST component:

Once inside the Updated_alleles_YYYYMMDD branch, The following steps are done:

In the script mlst.cdiph.sh, scroll down to ### Section I: stringMLST for C.diphtheriae ### near line 195. 

There is a section underneath there that says # Prepare stringMLST database

Below that line you will find this commented out line:

```
#stringMLST.py --getMLST -P $output_fullpath/stringmlstdb/corynebacterium --species "Corynebacterium diphtheriae" > /dev/    null 2>&1;
```

this is the old version for how the stringMLST databases used to be called and built.  Now we use this method:


#May 26, 2026 Updated to new database
``` bash
stringmlstdb=$output_fullpath/stringmlstdb
mkdir -p $stringmlstdb

echo -e $stringmlstdb
cp -v /path/to/CdMLST/20260420/*corynebacterium_* $stringmlstdb;
```

The directory stringmlstdb is made and where the database and reference inputs for stringmlst will be copied to and kept. Once the changes to the stringMLST files from the previous steps are completed, then you will go to line 226 and change the directory from where the files are called from.  If before, they were being called from 20260413 and the new rundate is 20260420, then 20260420 is what you will change the directory to.

C.) SRST2 component:

In Section III of mlst.cdiph.sh, you'll find this commented out line:

```
#getmlst.py --species "Corynebacterium diphtheriae" >/dev/null 2>&1;
```

This is where the alleles were downloaded from originally: https://pubmlst.org/data

and is the old version for how the SRST2 databases used to be called and built.  Now we use this method:

```bash
cp -v /path/to/CdMLST/20260420/Corynebacterium_diphtheriae.fasta $tmp_folder/;
cp -v /path/to/CdMLST/20260420/profiles_csv $tmp_folder/;
```

These lines are located near 398 and 399. You will go to these lines and edit these lines to call the new SRST2 reference genome files from the directory in which they are kept.

6. Testing the script:

Go into a session of rhel8 on mobaxterm, do qlogin and get to the mlst.cdiph.sh script. Use this command filled with the proper information to test if everything works.

```bash
./mlst.cdiph.sh --input /path/to/test-input-fastq-files/ --outdir /path/to/your-test-directory --hpc Rosalind --monitor --select YYYYMMDD
```

Then do summarize:

```bash
./Cd-MLST.summarize.pl -dir /path/to/your-test-directory/  -out CD_MLST_XSeqPlatform_RUNDATE.tsv -minor 0.1 
```

and check if your new alleles and expanded databases are showing up in the output directories:

For stringMLST:
/path/to/your-test-directory/stringmlstdb

the jobfile is located here:

```
/path/to/tmp_stringmlst

job_stringmlst.sh
```

For SRST2:
```
/path/to/your-test-directory/tmp_srst2
```

As a final check, you can also compare the results of the MLST run to previous results to check if the new result is identical to the old result, or even if they now show an exact match where before there was no match.

7.) Once it is confirmed that all the output files are present, correctly formatted and contain the correct information; then submit a ticket on gitlab for merging the Updated_alleles_YYYYMMDD to the master branch. The cd-mlst allele database pipeline should now be updated and ready for use.
