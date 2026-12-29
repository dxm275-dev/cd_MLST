#!/usr/bin/perl -w
# Author: M.R. Weigand [yrh8@cdc.gov]
# Editor: Diego Morales

use strict;
use Getopt::Long;
use File::Basename;

my$minor=0.1; #default minor allele frequency threshold
&GetOptions(
		'dir=s' => \my$dir,		# directory of results from mlst.cdiph.sh
		'subset=s' => \my$subset,		# option to summarize only select results matching a given string pattern
		'ignore' => \my$ignore, # option to ingore samples with incomplete results
      'force' => \my$force, # option to force overwrite existing output file
		'outdir=s' => \my$outdir, # option to specify output dir
      'minor=f' => \$minor, # option to set minor allele frequency threshold
		'out=s' => \my$out) or &HELP_MESSAGE;		# output filename
($dir and $out) or &HELP_MESSAGE;

#Step 1: Check for expected output dir structure from mlst.cdiph.sh
my$fulldir=qx( realpath $dir );
chomp $fulldir;
unless( -d "$fulldir" && -d "$fulldir/results_srst2" && -d "$fulldir/results_stringmlst") {
	print "\nERROR: Expected output sub-directories not found in $dir\n";
   &HELP_MESSAGE;
}

#validate minor allele frequency value
unless( $minor <= 1 ){
   print "\nERROR: Minor allele frequency threshold (-minor) must be a number <= 1.\n";
   &HELP_MESSAGE;
}

#look for srst2 output files, apply subset pattern if provided
my@srst2_results=();
if($subset){
   @srst2_results = < $fulldir/results_srst2/*$subset*__results.txt >;
}else{
   @srst2_results = < $fulldir/results_srst2/*__results.txt >;
}

if( scalar(@srst2_results) == 0 ){
   if($subset){ print "\nERROR: No SRST2 results found in $dir matching pattern '$subset'\n"}
   else{print "\nERROR: No SRST2 results found in $dir\n"}
   &HELP_MESSAGE;
}

#define output file and path
my$outfile="";
if($outdir){
   unless( -d $outdir ){
      system( "mkdir -p $outdir" );
   }
   $outfile = "$outdir/$out";
}else{
   system("mkdir -p $fulldir/results_summary/");
   $outfile = "$fulldir/results_summary/$out";
}
#check for existing output file.
if( -e "$outfile" ){
   unless($force){
      print "\nERROR: Output file already exists at \'$outfile\', use option '-force' to overwrite.\n";
      &HELP_MESSAGE;
   }
}

print "\nInput=\t$fulldir\n";
print "Output=\t$outfile\n\n";

#Step 2: Process SRST2 results and stringMLST results into hash object
my@header=("Sample","ST","atpA","dnaE","dnaK","fusA","leuA","odhA","rpoB","mismatches","uncertainty","depth_avg","maxMAF","depth_min","minor_AF","stringMLST_check","stringMLST_diff");
my@paired=();
my%hash=();

foreach my$srst2 (@srst2_results){
   (my$readid) = basename($srst2) =~ m/([\w-]+)(?=__mlst)/;
   print "\t$readid   \t...SRST2 ";

   #initialize blank placeholder object structure for results
   foreach my$h (@header){
      $hash{$readid}{srst2}{$h}='NA'; 
      $hash{$readid}{stringmlst}{$h}='NA';
   }
   #hardset sample = readid
   $hash{$readid}{srst2}{'Sample'}=$readid; 
   $hash{$readid}{stringmlst}{'Sample'}=$readid;

   #open srst2 output and store object as $hash{readid}{srst2}{ST}=22, $hash{readid}{srst2}{atpA}=5, etc
   my$flen=qx( cat $srst2 | wc -l );
   chomp$flen;
   open SRST2, "$srst2";
   while(my$s = <SRST2>){
      unless(($s =~ /^Sample/) || ($s =~ /failed/) || ($flen != 2)){
         chomp$s;
         my@ss = split("\t",$s);
         $ss[0]=$readid;
         foreach my$i (0..$#ss){
            if($header[$i] eq "depth_avg"){
               $hash{$readid}{srst2}{$header[$i]}=sprintf("%.2f",$ss[$i]);
            }elsif($header[$i] eq "maxMAF"){
               $hash{$readid}{srst2}{$header[$i]}=sprintf("%.4f",$ss[$i]);
            }else{
               $hash{$readid}{srst2}{$header[$i]}=$ss[$i];
            }
         }
      }
   }
   close SRST2;

   #open stringmlst output and store object as $hash{readid}{stringmlst}{ST}=22, $hash{readid}{stringmlst}{atpA}=5, etc
   if( -s "$fulldir/results_stringmlst/$readid\_stringmlst.txt" ){
      push(@paired,$readid);
   }elsif($ignore){
      print "...stringMLST results missing, skipping with option '-ignore'.\n";
      next;
   }else{
      print "\n\nERROR: Missing stringmlst output for \'$readid\', use option '-ignore' to skip.\n";
      &HELP_MESSAGE;
   }

   print "...stringMLST\n";
   my$slen=qx( cat $fulldir/results_stringmlst/$readid\_stringmlst.txt | wc -l );
   chomp$slen;
   if($slen > 2){ 
      next;
   };
   open STRING, "$fulldir/results_stringmlst/$readid\_stringmlst.txt";
   my@header_string=();
   while(my$s2 = <STRING>){
      chomp$s2;
      my@ss2 = split("\t",$s2);

      if($s2 =~ /^Sample/){
         @header_string=@ss2;
      }else{
         foreach my$y (0..$#ss2){
            $hash{$readid}{stringmlst}{$header_string[$y]}=$ss2[$y];
         }
      }
   }
   close STRING;
}

#Step 3: compare stored srst2 and stringmlst results; populate depth_min, check, and diff values; then print
my@alleles=("atpA","dnaE","dnaK","fusA","leuA","odhA","rpoB");
open OUT, ">$outfile";
print OUT join("\t",@header)."\n";

foreach my$r (@paired){    #} (sort keys %hash){
   my$matches=0;
   my@diffs=();
   my@depth_locus=();
   my@minor_af=();
   foreach my$a (@alleles){
      if( $hash{$r}{srst2}{$a} eq $hash{$r}{stringmlst}{$a} ){
         $matches++;
      }else{
         push(@diffs, ($a.$hash{$r}{stringmlst}{$a}) );
      }

      #determine depth-locus here
      if( $hash{$r}{srst2}{$a} eq "NA"){
         push(@depth_locus, 0);
      }else{
         my$depth = &DEPTH( $r, $a, $hash{$r}{srst2}{$a}, $fulldir );
         push(@depth_locus, $depth);
      }

      #check minor allele frequency here
      unless( $hash{$r}{srst2}{$a} eq "NA"){
         my$minoraf = &MINORAF( $r, $a, $hash{$r}{srst2}{$a}, $fulldir );
         if( $minoraf > $minor ){
            push(@minor_af, $a.":".$minoraf );
         }
      }
   }
   #capture min locus depth
   my@depth_sort = sort{$a <=> $b}@depth_locus;
   $hash{$r}{srst2}{depth_min} = sprintf("%.2f",$depth_sort[0]);
   #concatenate minor allele freq list >$minor
   if( scalar(@minor_af) > 0 ){
      $hash{$r}{srst2}{minor_AF} = join(";", @minor_af);
   }else{
      $hash{$r}{srst2}{minor_AF} = "NA";
   }

   if($matches == scalar@alleles){
      $hash{$r}{srst2}{stringMLST_check} = "Pass";
      $hash{$r}{srst2}{stringMLST_diff} = "NA";
   }else{
      $hash{$r}{srst2}{stringMLST_check} = "Fail";
      $hash{$r}{srst2}{stringMLST_diff} = join(";",@diffs);
   }
   my@out_row=();
   foreach (@header){
      push(@out_row,$hash{$r}{srst2}{$_})
   }
   print OUT join("\t",@out_row)."\n";

}

close OUT;

if($subset){
   print "\nFINISHED. Summarized ".scalar(@paired) ."/". scalar(@srst2_results) ." detected MLST results matching pattern \'$subset\'.\n\n";
}else{
   print "\nFINISHED. Summarized ".scalar(@paired) ."/". scalar(@srst2_results) ." detected MLST results.\n\n";
}

#####################
sub DEPTH {
   my($readid, $gene, $allele, $dir) = @_;
   $allele =~ s/[\*\?]//g;
   my$locus=$gene."_".$allele;
   my$cov = qx( grep -P "$locus\t" $dir/results_srst2/$readid*scores );
   chomp$cov;
   my@scov = split("\t", $cov);
   return( $scov[2] );
}

sub MINORAF {
   my($readid, $gene, $allele, $dir) = @_;
   my$locus=$gene."_".$allele;
   my$af = qx( grep -P "$locus\t" $dir/results_srst2/$readid*scores );
   chomp$af;
   my@saf = split("\t", $af);
   return( sprintf("%.2f",$saf[12]) );
}

sub HELP_MESSAGE { die "
.Description:
   Combine and summarize Corynebacterium MLST results output from 'mlst.cdiph.sh'.

.Usage: $0 -dir -out

   [mandatory]
   -dir	<dir>    Directory of results from 'mlst.cdiph.sh'.
   -out	<name>   Filename of output summary.

   [optional]
   -minor            Minor allele frequency threshold (default = 0.1)
   -force            Force overwrite existing output file.
   -ignore           Ignore incomplete results and include only samples with SRST2 and stringMLST results in output summary.
   -subset  <string> Only include results for sample names matching a given string pattern.
   -outdir  <dir>    Specify output filepath (Default = '\$dir/results_summary/')

   [dependencies]
   

" }
