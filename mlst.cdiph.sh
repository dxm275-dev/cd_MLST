#! /bin/sh

usage="\n
   ===========
   This script performs MLST for Corynebacterium using both stringMLST and SRST2. Software modules are loaded and executed on CDC's Aspen or Rosalind HPC.
   ===========

   Usage: $0 --input --outdir --hpc

   Parameters
   --input|-i		Input trimmed Illumina reads, ideally with filenames 'name_rundate_index_L001.trimmed.[12].fastq.gz'
                        can be provided either as:
                        
                        [1] File with 1-column list of full file paths
                        [2] Full path to directory containing paired read files
   
   			The reads must be in FastQ format, and can be compressed as *fastq.gz.

   --outdir|-o		Path to the new output directory of results files.
   --hpc|-c             HPC cluster (Aspen|Rosalind)


   Options
   --cleanup|-k         Cleanup large intermediate files from output directory.
   --force|-f           Ignore warnings and write to existing output directory, possibly overwriting existing results.
   --monitor|-m         Monitor array job submission progress on the cluster.
   --select|-s          Select subset of reads from '--input' matching a given string pattern (e.g. '20220612').
   --help|-h		This helpful message.

   ===========
   Dependenecies: 	
   ===========\n"

#parameter initialization and capture, from http://mywiki.wooledge.org/BashFAQ/035
indir=0;
ourdir=0;
force=0;
monitor=0;
cleanup=0;
hpc=0;
select="";
while :; do
    case $1 in
        -h|-\?|--help)
            echo -e "$usage";    # Display usage
            exit
            ;;
        -i|--input)       # Takes an option argument; ensure it has been specified.
            if [ "$2" ]; then
                indir=$2
                shift
            else
                echo 'ERROR: "--input" required.'
                echo -e "$usage";
                exit;
            fi
            ;;
        -o|--outdir)       
            if [ "$2" ]; then
                outdir=$2
                shift
            else
                echo 'ERROR: "--outdir" required.'
                echo -e "$usage";
                exit;
            fi
            ;;
        -c|--hpc)       
            if [ "$2" ]; then
                hpc=${2,,}
                shift
            else
                echo 'ERROR: "--hpc" required.'
                echo -e "$usage";
                exit;
            fi
            ;;
       	-f|--force)       
            force=1;
            ;;
       	-m|--monitor)       
            monitor=1;
            ;;
       	-k|--cleanup)       
            cleanup=1;
            ;;
        -s|--select)
            if [ "$2" ]; then
                select=$2
                shift
            else
                echo 'ERROR: "--select" requires definition.'
                echo -e "$usage";
                exit;
            fi
            ;;
        --)              # End of all options.
            shift
            break
            ;;
        -?*)
            printf 'ERROR: Unknown option: %s\n' "$1" >&2
            echo -e "$usage";
            exit;
            ;;
        *)               # Default case: No more options, so break out of the loop.
            break
    esac
    shift
done

if [[ "$indir" == 0 || "$outdir" == 0 || "$hpc" == 0 ]]; then
	echo -e "\nERROR: Missing paramter(s).";
	echo -e "$usage";
	exit;
fi
###check hpc correct and matches hostname
host=$(hostname | sed 's/biolinux/aspen/g');
if [[ "$hpc" != "aspen" && "$hpc" != "rosalind" ]]; then
        echo 'ERROR: "--hpc" must be set to "Aspen" or "Rosalind"'; 
        echo -e "$usage";
        exit;
fi
sge='';
if [[ "$hpc" == "aspen" && "$host" == *"aspen"* ]]; then
        sge="Aspen";

#elif [[ "$hpc" == "rosalind" && "$host" == *"node"* ]]; then
elif [[ "$hpc" == "rosalind" && "$host" == *"-"* ]]; then #nettie update
	sge="Rosalind";

#elif [[ "$hpc" == "rosalind" && "$host" == *"rosalind"* ]]; then  #need to confirm running interactive job on rosalind, hostname ~= "node000.hpc.biotech.cdc.gov"
elif [[ "$hpc" == "rosalind" && "$host" != rosalind-* ]]; then #nettie update
        echo "ERROR: --hpc ($hpc) must be used from an interactive job (first run 'qlogin'), not the login node ($host).";
        echo -e "$usage";
        exit;
else
        echo "ERROR: --hpc ($hpc) does not match hostname ($host).";
        echo -e "$usage";
        exit;
fi

input_fullpath=$(realpath $indir);
output_fullpath=$(realpath $outdir);
if [[ -d "$output_fullpath" ]] && [[ "$force" == 0 ]]; then
        echo -e "\nERROR: Output directory already exists. Use '--force' to write outputs there anyway.";
	echo -e "$usage";
	exit;
fi

### Section 0: confirm inputs and prepare files
echo -e "\nSection 0: Input validation and file prep";
mkdir -p $output_fullpath/tmp_stringmlst; 
worklist_file=$output_fullpath/tmp_stringmlst/tmp_worklist_stringmlst;
inputlist_file=$output_fullpath/readlist.tsv;
echo -ne > $worklist_file; #initialize empty worklist

# check if input is a directory or file list -- ADD R2 FILE CONTENT VALIDATION
indir_count=0;
if [[ -f "$indir" ]]; then
        #does the list contain real filepaths?
        for f in $(cat $indir | grep "1.fastq.gz" | grep "$select"); do
                if [[ -f "$f" ]]; then
                        ((indir_count++));
                        echo $f >> $worklist_file
                else 
                        echo -e "\nERROR: input file not found - $f";
                       	echo -e "$usage";
	                exit;
                fi

        done

elif [[ -d "$indir" ]]; then
        #does the folder contain reads
        indir_count=$(find $indir/*1.fastq.gz | grep "$select" | wc -l);
        if [ $indir_count -eq 0 ]; then
                echo -e "\nERROR: no valid read files found in $indir";
                echo -e "$usage";
	        exit;
        fi

        find $(realpath $indir/*1.fastq.gz) | grep "$select" | sort > $worklist_file;        

else 
	echo -e "\nERROR: input not found ($indir)";
	echo -e "$usage";
	exit;
fi
echo -e "\tFound $indir_count valid FASTQ inputs in $indir";
#cat $worklist_file;
cp $worklist_file $inputlist_file;
worklist_size=$(cat $worklist_file | wc -l);

### Section I: stringMLST for C.diphtheriae ###
echo -e "\nSection I: stringMLST"

# results and logs
result_folder=$output_fullpath/results_stringmlst
log_folder=$output_fullpath/log_stringmlst
error_folder=$output_fullpath/error_stringmlst

# temporary folder
tmp_folder=$output_fullpath/tmp_stringmlst
# job script is the task to be submitted 
job_script=$tmp_folder/job_stringmlst.sh;

mkdir -p $tmp_folder
mkdir -p $log_folder
mkdir -p $error_folder
mkdir -p $result_folder

# Prepare stringMLST database
echo -e "\tPreparing updated allele database.";
#module load stringMLST;
module --ignore-cache load "stringmlst/0.6.3";

#Will leave this one as is for now (20260414)
#stringMLST.py --getMLST -P $output_fullpath/stringmlstdb/corynebacterium --species "Corynebacterium diphtheriae" > /dev/null 2>&1;

#July 06, 2026 Updated to new database
stringmlstdb=$output_fullpath/stringmlstdb
mkdir -p $stringmlstdb

echo -e $stringmlstdb
cp -v /scicomp/groups-pure/PDL/CdMLST/20260706/*corynebacterium_* $stringmlstdb;

# generate qsub job script 
echo '#!/bin/bash' >$job_script
echo 'source /etc/profile' >>$job_script
echo '#$ -q short.q' >>$job_script
if [[ "$hpc" == "rosalind" ]]; then # add extra resource params for rosalind hpc
        echo '#$ -l max_mem=8G' >>$job_script
        echo '#$ -l max_runtime=600' >>$job_script
fi
echo 'i=$SGE_TASK_ID' >>$job_script
echo 'file1=$(awk 'NR==i' i=$i '$worklist_file')' >>$job_script
echo 'file1_name=${file1##*/}' >>$job_script
echo 'base_name=${file1_name%.trimmed*}' >>$job_script
echo 'file2=${file1/1.fastq.gz/2.fastq.gz}' >>$job_script
#echo 'module load stringMLST' >> $job_script
echo 'module --ignore-cache load stringmlst/0.6.3' >> $job_script
echo "stringMLST.py --predict -P $output_fullpath/stringmlstdb/corynebacterium -1 \$file1 -2 \$file2 > $result_folder/\${base_name}_stringmlst.txt" >> $job_script
echo "sed -i '/^Sample/!s/^[[:alnum:][:punct:]]*/'\"\${base_name}\"'/g' $result_folder/\${base_name}_stringmlst.txt" >> $job_script

# submit job and check status
total_elapsed=0
total_done=0
total_count=$worklist_size
echo -e "\tThere are $total_count jobs in total."
stringjob=0;

if [[ "$monitor" == 1 ]]; then
	echo -e "\n\tJob Progress: $total_done/$total_count"

        job_msg=$(qsub -t 1:$worklist_size:1 -tc 40 -e $error_folder -o $log_folder $job_script)

	echo -e "\t$job_msg"

	elapsed=0
	job_id=$(echo $job_msg | grep -oP "Your job-array \K[0-9]*")
	if [ -n "$job_id" ]; then
		echo -e "\tJob submission done. Job-array: $job_id.1-$worklist_size:1"
		echo -ne "\tChecking job status..."

		while sleep 10; do
			echo -n "."
			elapsed=$((elapsed+10))
			stat_msg=$(qstat | grep $USER | grep $job_id)
			if [ -z "$stat_msg" ]; then
				echo "Done. Processed $worklist_size jobs within $elapsed seconds."
				break
			fi	
		done
	else
		echo -e "\tJob submission failed. Re-submitting $worklist_size jobs..."
		sleep 10
		continue
	fi
	total_elapsed=$((total_elapsed+elapsed))

	# check results
	worklist_undone_file="$worklist_file".undone
	rm -f $worklist_undone_file

	echo -ne "\tChecking results..." 
	count_done=0
	
	for ((i=1;i<=worklist_size;i++)); do
		file1=$(awk NR==i i=$i $worklist_file)
		file1_name=${file1##*/}
		base_name=${file1_name%.trimmed*}
		result=$(find $result_folder -name $base_name*.txt )
		#echo $result
		if [ -s "$result" ]; then
			result_str=$(awk NR==1 $result)
			#echo $result_str
			if [[ "$result_str" == $'Sample\tatpA'* ]]; then
				count_done=$((count_done+1))
				continue
			fi
		fi
		
		echo $file1 >>$worklist_undone_file 
	done
	total_done=$((total_done+count_done))

	echo "Submmited $worklist_size jobs. Successfully completed $count_done jobs. "
	if [ $count_done -eq 0 ]; then
		echo "Cannot complete any job on this submission. Terminate now."
		exit 1
	fi

	if [ ! -s $worklist_undone_file ]; then
		echo -en "\n\tAll done!"
		echo " Processed $total_done jobs within $total_elapsed seconds."
		break 
	fi
	cat $worklist_undone_file > $worklist_file
	worklist_size=$(cat $worklist_file | wc -l)
	echo -e "\tRe-submitting $worklist_size jobs..."
	sleep 3
else
        #just submit the job array and move on, don't wait for jobs to complete
       	echo -e "\n\tJob array size: $total_count"
        job_msg=$(qsub -t 1:$worklist_size:1 -tc 40 -e $error_folder -o $log_folder $job_script)
	echo -e "\t$job_msg"
       	job_id=$(echo $job_msg | grep -oP "Your job-array \K[0-9]*")
        stringjob=$job_id;

fi


####Section II Change .trimmed. to .trimmed_ prior to SRST2-MLST analysis
echo -e "\nSection II: File preparation for SRST2-MLST"

mkdir -p $output_fullpath/tmp_srst2/links;
worklist_file=$tmp_folder/tmp_worklist_srst2
echo -n > $worklist_file;

for file in $(cat $inputlist_file); do
        file_=$(basename $file | sed 's/trimmed./trimmed_/');
	ln -f -s $file $output_fullpath/tmp_srst2/links/$file_;

        echo "$output_fullpath/tmp_srst2/links/$file_" >> $worklist_file;

        f2=$(echo $file | sed 's/1.fastq/2.fastq/');
        f2_=$(basename $f2 | sed 's/trimmed./trimmed_/');
	ln -f -s $f2 $output_fullpath/tmp_srst2/links/$f2_;

done

echo -e "\tFastq file symlinks created."

####Section III SRST2-MLST for C.diphtheriae 
echo -e "\nSection III: SRST2-MLST"

# results and logs
result_folder=$output_fullpath/results_srst2
log_folder=$output_fullpath/log_srst2
error_folder=$output_fullpath/error_srst2

# temporary foder
tmp_folder=$output_fullpath/tmp_srst2
# job script is the task to be submitted
job_script=$tmp_folder/job_srst2.sh

mkdir -p $tmp_folder
mkdir -p $log_folder
mkdir -p $error_folder
mkdir -p $result_folder

worklist_size=$(cat $worklist_file | wc -l)

if [ $worklist_size -eq 0 ]; then
        echo -e "\nERROR: No valid input data in $worklist_file\n"
        exit 1
fi

# Prepare srst2  MLST database
#module load srst2
module --ignore-cache load srst2/0.2.0
module --ignore-cache load bowtie2/2.2.9 

echo -e "\tPreparing updated allele database.";

#This is where the alleles were downloaded from originally: https://pubmlst.org/data
#getmlst.py --species "Corynebacterium diphtheriae" >/dev/null 2>&1;

#Will copy (cp), instead of moving (mv) the profiles_csv & alleles_fasta files from new directory given by PDL team, needed to do cat of .fas allele files in the new directory to get new alleles_fasta.
#Corynebacterium_diphtheriae.fasta copied from NextSeq_res_20260323 run
# PDL Directory as of 07/06/2026
cp -v /scicomp/groups-pure/PDL/CdMLST/20260706/Corynebacterium_diphtheriae.fasta $tmp_folder/;
cp -v /scicomp/groups-pure/PDL/CdMLST/20260706/profiles_csv $tmp_folder/;

bowtie2-build -f $tmp_folder/Corynebacterium_diphtheriae.fasta $tmp_folder/Corynebacterium_diphtheriae.fasta >/dev/null 2>&1; 

# generate qsub job script
echo '#!/bin/bash -l' >$job_script
echo '#$ -q short.q' >>$job_script
echo '#$ -pe smp 2-4' >>$job_script;
if [[ "$hpc" == "rosalind" ]]; then # add extra resource params for rosalind hpc
        echo '#$ -l max_mem=128G' >>$job_script
        echo '#$ -l max_runtime=1000' >>$job_script
fi
echo 'i=$SGE_TASK_ID' >>$job_script
echo 'file1=$(awk 'NR==i' i=$i '$worklist_file')' >>$job_script
echo 'file1_name=${file1##*/}' >>$job_script
echo 'base_name=${file1_name%.trimmed*}' >>$job_script
echo 'file2=${file1/1.fastq.gz/2.fastq.gz}' >>$job_script
#echo 'module load srst2 bowtie2/2.1.0' >>$job_script 
echo 'module load --ignore-cache srst2/0.2.0 bowtie2/2.2.9' >>$job_script 
echo "srst2 --threads \$NSLOTS --save_scores --output $result_folder/\$base_name --input_pe \$file1 \$file2 --mlst_db $tmp_folder/Corynebacterium_diphtheriae.fasta --mlst_definitions $tmp_folder/profiles_csv --mlst_delimiter _" >>$job_script
echo "sed -i '/^Sample/!s/^[[:alnum:][:punct:]]*/'\"\${base_name}\"'/g' $result_folder/\${base_name}__mlst__Corynebacterium_diphtheriae__results.txt" >> $job_script

if [[ "$cleanup" == 1 ]]; then
        echo "rm $result_folder/\$base_name\_*.bam $result_folder/\$base_name\_*.pileup" >>$job_script;
else
        echo "gzip -f $result_folder/\$base_name\_*.bam" >>$job_script;
        echo "gzip -f $result_folder/\$base_name\_*.pileup" >>$job_script;
fi


# submit job and check status
total_elapsed=0
total_done=0
total_count=$worklist_size
echo -e "\tThere are $total_count jobs in total."

if [[ "$monitor" == 1 ]]; then
        echo -e "\tJob Progress: $total_done/$total_count"

        job_msg=$(qsub -t 1:$worklist_size:1 -tc 40 -e $error_folder -o $log_folder $job_script)

        echo -e "\t$job_msg"

        elapsed=0
        job_id=$(echo $job_msg | grep -oP "Your job-array \K[0-9]*")
        if [ -n "$job_id" ]; then
                echo -e "\tJob submission done. Job-array: $job_id.1-$worklist_size:1"
                echo -ne "\tChecking job status..."

                while sleep 10; do
                        echo -n "."
                        elapsed=$((elapsed+10))
                        stat_msg=$(qstat | grep $USER | grep $job_id)
                        if [ -z "$stat_msg" ]; then
                                echo "Done. Processed $worklist_size jobs within $elapsed seconds."
                                break
                        fi
                done
        else
                echo -e "\tJob submission failed. Re-submitting $worklist_size jobs..."
                sleep 10
                continue
        fi
        total_elapsed=$((total_elapsed+elapsed))

        # check results
        worklist_undone_file="$worklist_file".undone
        rm -f $worklist_undone_file

        echo -ne "\tChecking results..."
        count_done=0

        for ((i=1;i<=worklist_size;i++)); do
                file1=$(awk NR==i i=$i $worklist_file)
                file1_name=${file1##*/}
                base_name=${file1_name%.trimmed*}
                result=$(find $result_folder -name $base_name*.txt )
                if [ -s "$result" ]; then
                        result_str=$(awk NR==1 $result)
                        if [[ "$result_str" == $'Sample\tST'* ]]; then
                                count_done=$((count_done+1))
                                continue
                        fi
                fi
                echo $file1 >>$worklist_undone_file
        done
        total_done=$((total_done+count_done))

        echo -e "\tSubmmited $worklist_size jobs. Successfully completed $count_done jobs. "
        if [ $count_done -eq 0 ]; then
                echo -e "\nERROR: Cannot complete any job in this submission. Terminating now."
                exit 1
        fi

        if [ ! -s $worklist_undone_file ]; then
                echo -ne "\n\tAll done!"
                echo " Processed $total_done jobs within $total_elapsed seconds."
                break
        fi
        cat $worklist_undone_file > $worklist_file
        worklist_size=$(cat $worklist_file | wc -l)
        echo -e "\tRe-submitting $worklist_size jobs..."
        sleep 3
else
        #just submit the job array and move on, don't wait for jobs to complete
       	echo -e "\n\tJob array size: $total_count"
        job_msg=$(qsub -t 1:$worklist_size:1 -tc 40 -e $error_folder -o $log_folder $job_script)
	echo -e "\t$job_msg"
	job_id=$(echo $job_msg | grep -oP "Your job-array \K[0-9]*")
fi

if [[ "$monitor" == 1 ]]; then
        echo -e "\nCheers! The MLST calculations for C.diphtheriae have successfully completed!\n"
else
        echo -e "\nCheers! The MLST calculations for C.diphtheriae have submitted to $sge HPC with job ids:\n";
        echo -e "\tstringMLST:\t$stringjob";
        echo -e "\tSRST2:\t\t$job_id\n";

fi


