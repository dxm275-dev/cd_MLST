#! /bin/sh

################################################################################
# torsten_mlst.cdiph_v2.sh
#
# Purpose:
#   - Run stringMLST on paired trimmed reads (array job).
#   - Create symlinks and a worklist for torsten_mlst (shovill -> mlst).
#   - Run shovill to assemble per-sample and then run mlst on contigs (array job).
#
# Usage:
#   ./torsten_mlst.cdiph_v2.sh --input <dir_or_list> --outdir <outdir> --hpc <Aspen|Rosalind> [--monitor] [--select <pattern>] [--cleanup] [--force]
#
# Notes:
#   - Uses qsub array jobs (SGE) for per-sample tasks and monitors progress if --monitor specified.
#   - Assumes shovill is available on the compute nodes (activate conda or export PATH in job script if needed).
#   - Outputs are placed under <outdir>/results_stringmlst and results_torsten_mlst.
################################################################################

# ----------------------------- #
# === Section: CLI parsing ===  #
# ----------------------------- #

usage="\n
   ===========
   This script performs MLST for Corynebacterium using both stringMLST and torsten_mlst (shovill + mlst). Software modules are loaded and executed on CDC's Aspen or Rosalind HPC.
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
NSLOTS=0	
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
	-p|--cpus)
            if [ -n "$2" ] && [[ "$2" =~ ^[0-9]+$ ]]; then NSLOTS=$2; shift; else echo 'ERROR: "--cpus" requires an integer argument.'; echo -e "$usage"; exit 1; fi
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

### TIMING START ###
Torsten_MLST_START_TS=$(date +%s)
### TIMING START END ###


# ----------------------------- #
# === Section: HPC checks ===   #
# ----------------------------- #

host=$(hostname | sed 's/biolinux/aspen/g');
if [[ "$hpc" != "aspen" && "$hpc" != "rosalind" ]]; then
        echo 'ERROR: "--hpc" must be set to "Aspen" or "Rosalind"'; 
        echo -e "$usage";
        exit;
fi
sge='';
if [[ "$hpc" == "aspen" && "$host" == *"aspen"* ]]; then
        sge="Aspen";

elif [[ "$hpc" == "rosalind" && "$host" == *"-"* ]]; then #nettie update
	sge="Rosalind";

elif [[ "$hpc" == "rosalind" && "$host" != rosalind-* ]]; then #nettie update
        echo "ERROR: --hpc ($hpc) must be used from an interactive job (first run 'qlogin'), not the login node ($host).";
        echo -e "$usage";
        exit;
else
        echo "ERROR: --hpc ($hpc) does not match hostname ($host).";
        echo -e "$usage";
        exit;
fi

# ----------------------------- #
# === Section: path setup ===   #
# ----------------------------- #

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


# Gather the R1 files &  ADD R2 FILE CONTENT VALIDATION, Supports directories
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

# ---------------------------------------------------- #
# === Section I: stringMLST for C. diphtheriae ===     #
# ---------------------------------------------------- #
echo -e "\nSection I: stringMLST"

# prepare results and logs directories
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

# load/update stringMLST database and copy files
echo -e "\tPreparing updated allele database.";
#module load stringMLST;
module --ignore-cache load "stringmlst/0.6.3";

#July 06, 2026 Updated to new database generated by PDL team
stringmlstdb=$output_fullpath/stringmlstdb
mkdir -p $stringmlstdb

echo -e $stringmlstdb
cp -v /scicomp/groups-pure/PDL/CdMLST/20260706/*corynebacterium_* $stringmlstdb;

# generate qsub job script for stringMLST (Array)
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
#echo -e "file2 is $file2"
#echo 'module load stringMLST' >> $job_script
echo 'module --ignore-cache load stringmlst/0.6.3' >> $job_script
echo "stringMLST.py --predict -P $output_fullpath/stringmlstdb/corynebacterium -1 \$file1 -2 \$file2 > $result_folder/\${base_name}_stringmlst.txt" >> $job_script
echo "sed -i '/^Sample/!s/^[[:alnum:][:punct:]]*/'\"\${base_name}\"'/g' $result_folder/\${base_name}_stringmlst.txt" >> $job_script

# submit stringMLST job Array and check status (monitor or background)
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

	# check results for stringMLST: confirm files exist and are non-empty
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


# ------------------------------------------ #
# === Section II: formmating & symlinks ===  #
# ------------------------------------------ #

echo -e "\nSection II: File preparation for torsten_mlst"

# create tmp_torsten_mlst_links area for symlinks
tmp_torsten_dir=$output_fullpath/tmp_torsten_mlst_links
links_dir=$tmp_torsten_dir/links
worklist_file=$tmp_torsten_dir/tmp_worklist_torsten_mlst
mkdir -p "$links_dir"
echo -n > "$worklist_file";

#### Change .trimmed. to .trimmed_ prior to torsten_mlst analysis
for file in $(cat $inputlist_file); do
        file_=$(basename "$file" | sed 's/trimmed./trimmed_/');
	ln -f -s "$file" "$links_dir/$file_";

        echo "$links_dir/$file_" >> "$worklist_file";

        f2=$(echo "$file" | sed 's/1.fastq/2.fastq/');
        f2_=$(basename "$f2" | sed 's/trimmed./trimmed_/');
	ln -f -s "$f2" "$links_dir/$f2_";

done

echo -e "\tFastq file symlinks created in $links_dir."

# --------------------------------------------------- #
# === Section III: shovill -> mlst (torsten_mlst) === #
# --------------------------------------------------- #
####Assemble with shovill then MLST (torsten_mlst)
echo -e "\nSection III: Assemble with shovill then MLST (torsten_mlst)"
#conda activate mlst

export PATH=/scicomp/home-pure/rtf4/my_conda_envs/mlst/bin:$PATH


# Preparing the results and logs dirs & files  (assembly + mlst) — labeled torsten_mlst
result_folder=$output_fullpath/results_torsten_mlst
log_folder=$output_fullpath/log_torsten_mlst
error_folder=$output_fullpath/error_torsten_mlst

# temporary folder and links (tmp_torsten_mlst_links used earlier)
tmp_folder=$output_fullpath/tmp_torsten_mlst_links
links_dir=$tmp_folder/links
job_script=$tmp_folder/job_shovill_torsten_mlst.sh
worklist_file=$tmp_folder/tmp_worklist_torsten_mlst

mkdir -p "$tmp_folder"
mkdir -p "$links_dir"
mkdir -p "$log_folder"
mkdir -p "$error_folder"
mkdir -p "$result_folder"

worklist_size=$(cat "$worklist_file" | wc -l)

if [ "$worklist_size" -eq 0 ]; then
        echo -e "\nERROR: No valid input data in $worklist_file\n"
        exit 1
fi

# Load mlst module info now (jobs will also load shovill and mlst inside the job)
module --ignore-cache load mlst/2.23.0 || true

echo -e "\tPreparing MLST database files (copied to tmp folder)."

# Copy MLST fasta & profiles like previously
cp -v /scicomp/groups-pure/PDL/CdMLST/20260706/Corynebacterium_diphtheriae.fasta "$tmp_folder"/
cp -v /scicomp/groups-pure/PDL/CdMLST/20260706/profiles_csv "$tmp_folder"/

#establish basename
base_name="${file1##*/}"
echo -e "base name is $base_name"
base_name="${base_name%%.trimmed*}"
base_name=${file1%.trimmed*}
base_name=${base_name%.1.fastq.gz}
base_name=${base_name%.R1.fastq.gz}
base_name=${base_name%.fastq.gz}
#echo -e "\nBase Name is "$base_name"\n"

# Submit shovill jobs
# Set up a way to see the progress
shovill_count=0
worklist_size=$(wc -l < "$inputlist_file")

# Simpler Shovill Loop
for file1 in $(cat $inputlist_file); do
        #echo -e "\ninputlist_file is "$inputlist_file"\n"
        base_name0="${file1##*/}"
        #base_name1=${base_name0%.trimmed*}
        base_name1=${base_name0%.1.fastq.gz}
        #echo -e "base name is $base_name1"
	#echo -e "result folder is $result_folder\n"
        #outdir_shovill="${result_folder}/${base_name1}_shovill_outdir"
	outdir_shovill="${result_folder}"
        mkdir -p $outdir_shovill
        echo -e "\noutdir is $outdir_shovill\n"
        file2=${file1/1.fastq.gz/2.fastq.gz} #regex test
        echo -e "file 1 is $file1\n"
        echo -e "file 2 is $file2\n"
        echo -e "cpus is $NSLOTS\n"
	#Count the Progress
	shovill_count=$((shovill_count+1))
	printf "[shovill] Processing %s (%d/%d)\n" "$base_name1" "$shovill_count" "$worklist_size"
        #send the command for shovill with current directory and environment
        qsub -cwd -V -N shovill -o $log_folder  -e $error_folder  \
                ./shovil_assembly_shorted_r1-r2.sh \
                --outdir $outdir_shovill \
                --r1 $file1 --r2 $file2 --cpus $NSLOTS
done


##Wait for All qsubs to finish for shovill

echo -e "Waiting for all qsubs to finish for shovill...\n"
echo 'sleep 1' | qsub -cwd -j Y -o $tmp_folder -hold_jid shovill -sync y
echo -e "\nShovill Run Finished.\n"


#torsten mlst loop

echo -e "Beginning Torsten_MLST Run."
echo 'module --ignore-cache load mlst/2.23.0' >>"$job_script"

# Build array of contigs (safe: use a temp file to avoid subshell array issues)
tmp_contigs_list="${tmp_jobdir:-$output_fullpath/tmp_torsten_mlst_links}/contigs_list.txt"
mkdir -p "$(dirname "$tmp_contigs_list")"
find "$result_folder" -maxdepth 3 -type f -name 'contigs.fa' -print | sort > "$tmp_contigs_list"

#cat "$tmp_contigs_list"

contig_paths=()
while IFS= read -r p; do
    contig_paths+=("$p")
done < "$tmp_contigs_list"
rm -f "$tmp_contigs_list"

echo "Found ${#contig_paths[@]} contigs under $result_folder"

# Submit torsten jobs
# Set up a way to see the progress
torsten_count=0
total_contigs=${#contig_paths[@]}

# Simpler Torsten_MLST Loop
for contigs in "${contig_paths[@]}"; do
    # derive sample & set outdir/log names
    outdir_shovill=$(dirname "$contigs")
    sample=$(basename "$outdir_shovill")
    sample=${sample%_shovill_outdir}   # normalized shovill directory output
    torsten_out="$result_folder"       # shared results dir
    mkdir -p "$torsten_out"

    echo -e "\ncontigs is $contigs for sample $sample\n"

    # per-sample log filenames to avoid clobbering
    stdout_log="$log_folder/${sample}.torsten_mlst.log"
    stderr_log="$error_folder/${sample}.torsten_mlst.err"
    
    #Count the progress
    torsten_count=$((torsten_count+1))
    printf "[torsten] Submitting %s (%d/%d)\n" "$sample" "$torsten_count" "$total_contigs"
    # submit the job (use absolute script path or ensure -cwd is correct)
    qsub -cwd -V -N "torsten_${sample}" \
        -o "$stdout_log" -e "$stderr_log" \
        ./torsten.mlst.typer.short.sh --contigs-file "$contigs" --outdir "$torsten_out"
done

##Wait for All qsubs to finish for torsten-mlst

echo -e "Waiting for all qsubs to finish for Torsten-MLST...\n"
echo 'sleep 1' | qsub -cwd -j Y -o $tmp_folder  -hold_jid Torsten-MLST -sync y
echo -e "\nTorsten-MLST Run Finished.\n"


# ----------------------------- #
# === Final summary ===         #
# ----------------------------- #

### TIMING RESULT STOP ###
Torsten_MLST_END_TS=$(date +%s)
ELAPSED_SEC=$((Torsten_MLST_END_TS - Torsten_MLST_START_TS)) 
hours=$((ELAPSED_SEC/3600))
mins=$(((ELAPSED_SEC%3600)/60))
secs=$((ELAPSED_SEC%60))
printf "\nTotal elapsed time: %02d:%02d:%02d (hh:mm:ss) = %d seconds\n" "$hours" "$mins" "$secs" "$ELAPSED_SEC" >&2
### TIMING RESULT END ###

#Final Messages and Closure
if [[ "$monitor" == 1 ]]; then
    echo -e "\nCheers! The MLST calculations for C.diphtheriae have successfully completed!\n"
else
    echo -e "\nCheers! The MLST calculations for C.diphtheriae have submitted to $sge HPC with job ids:\n";
    echo -e "\tstringMLST:\t$stringjob";
    echo -e "\ttorsten_mlst:\t$job_id\n";
fi

exit
