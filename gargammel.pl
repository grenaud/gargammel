#!/usr/bin/perl


use strict;
use warnings;
use Getopt::Long;
use Cwd 'abs_path';
use List::Util qw(min max);
use Scalar::Util qw(looks_like_number);
use Data::Dumper;
use File::Copy;
use Time::HiRes qw/ time sleep /; use POSIX (); use File::Temp (); use File::Path ();

my $mock =0; my (%fragjobs, %deamjob);   # the commands of the fragSim and deamSim stages, see runFragDeamStages()


sub checkDeamParam{
  my ($briggs,$matfile) = @_;


  if ( (defined $matfile) ) {

    if ( !(-e $matfile."5.dat")) {
      die "Matrix file ".$matfile."5.dat does not exists\n";
    }

    if ( !(-e $matfile."3.dat")) {
      die "Matrix file ".$matfile."3.dat does not exists\n";
    }

  }

  if ( (defined $briggs) ) {
    my @arr=split(",",$briggs);

    if ($#arr != 3) {
      die "The option for -damage must be 4 comma-delimited numbers, found ".($#arr+1)." parameters in ".$briggs."\n";
    }

    if (!looks_like_number($arr[0])) {
      die "The option for -damage must be 4 comma-delimited numbers, parameter 1 :".$arr[0]." must be a number\n";
    }
    if (!looks_like_number($arr[1])) {
      die "The option for -damage must be 4 comma-delimited numbers, parameter 2 :".$arr[1]." must be a number\n";
    }
    if (!looks_like_number($arr[2])) {
      die "The option for -damage must be 4 comma-delimited numbers, parameter 3 :".$arr[2]." must be a number\n";
    }
    if (!looks_like_number($arr[3])) {
      die "The option for -damage must be 4 comma-delimited numbers, parameter 4 :".$arr[3]." must be a number\n";
    }
  }


  if ( (defined $matfile) &&
       (defined $briggs)  ) {
    die "Specify either -matfile or -damage but not both\n";
  }

}

sub copycmd{
  my ($source,$destination) = @_;
  print STDERR "copying  ". $source." to ".$destination."\n";
  if($mock != 1){
    copy( $source,$destination ) or die "Copy file failed: $!";
  }
}


# Master seed given with --seed, and a counter so each sub-program invocation
# gets its own derived seed.  Handing the same seed to every program would make
# them share a random stream; deriving one per call keeps the whole pipeline
# reproducible while leaving the individual streams independent.
my $seed;
my $seedcounter = 0;

sub seedArg{
  my ($flag) = @_;
  return "" unless (defined $seed);
  $seedcounter++;
  return " ".$flag." ".(($seed + $seedcounter) % 4294967291)." ";
}

# A word for the shell: unchanged when it is made only of characters the
# shell leaves alone (so that --mock stays readable), single-quoted otherwise.
# Every file name and user-given value that goes into a command goes
# through it, so that names with spaces or quotes work.
sub shq{
  my ($w) = @_;
  return "''" if($w eq "");
  return $w if($w =~ m{^[A-Za-z0-9_./,:=+\@%-]+$});
  $w =~ s/'/'\\''/g;
  return "'".$w."'";
}

sub runcmd{
  my ($cmdtorun, $exectorun, $statusgiven) = @_;   # runs $exectorun instead if given; see runFragDeamStages() for $statusgiven

  print STDERR "running cmd ". $cmdtorun."\n" if(!(defined $statusgiven));
  if($mock != 1){
    my @argstorun = ( "bash", "-c", (defined $exectorun ? $exectorun : $cmdtorun) );

    if( (defined $statusgiven ? ($? = $statusgiven) : system(@argstorun)) != 0 ){
      die "system  cmd $cmdtorun failed: $?"
    }else{
    }
  }

}

sub runcmdforce{
  my ($cmdtorun) = @_;

  print STDERR "running cmd ". $cmdtorun."\n";

  my @argstorun = ( "bash", "-c", $cmdtorun );

  if (system(@argstorun) != 0) {
    die "system  cmd $cmdtorun failed: $?"
  } else {
  }
}






sub runcmdReturnOutput {
  my $command = join ' ', @_;
  reverse ($_ = qx{$command 2>&1}, $? >> 8);
}

sub listdir {
  my ($dirtolist) = @_;
  my @arrayToReturn;
  opendir(DIR,$dirtolist) or die "Cannot open directory ".$!;
  while(my $dir = readdir(DIR)){
    if($dir eq "."){
      next;
    }

    if($dir eq ".."){
      next;
    }

    if(-d $dirtolist."".$dir){
      #print "dir ".$dirtolist."".$dir."\n";
      push(@arrayToReturn,$dirtolist."".$dir."/");
    }
  }
  close(DIR);
  return sort @arrayToReturn;   # sorted: readdir() order depends on the filesystem, and seeds are handed out in this order
}


sub listdirFai {
  my ($dirtolist) = @_;
  my @arrayToReturn;
  opendir(DIR,$dirtolist) or die "Cannot open directory ".$!;
  while(my $dir = readdir(DIR)){
    if($dir eq "."){
      next;
    }

    if($dir eq ".."){
      next;
    }

    if(-f $dirtolist."".$dir){
      #print "dir ".$dirtolist."".$dir."\n";
      if($dir =~ /.fai$/  ){
	push(@arrayToReturn,$dirtolist."".$dir);
      }
    }
  }
  close(DIR);
  return sort @arrayToReturn;   # sorted: readdir() order depends on the filesystem, and seeds are handed out in this order
}

sub listdirFa {
  my ($dirtolist) = @_;
  my @arrayToReturn;

  opendir(DIR,$dirtolist) or die "Cannot open directory ".$!;
  while(my $dir = readdir(DIR)){
    if($dir eq "."){
      next;
    }

    if($dir eq ".."){
      next;
    }

    if(-f $dirtolist."".$dir){

      if($dir =~ /.fa$/       ||
	 $dir =~ /.fa.gz$/    ||
	 $dir =~ /.fna$/      ||
	 $dir =~ /.fasta$/    ||
	 $dir =~ /.fasta.gz$/ ){
	push(@arrayToReturn,$dirtolist."".$dir);
      }
    }
  }
  close(DIR);
  return sort @arrayToReturn;   # sorted: readdir() order depends on the filesystem, and seeds are handed out in this order
}


sub listdirCdir {
  my ($dirtolist) = @_;
  my @arrayToReturn;
  opendir(DIR,$dirtolist) or die "Cannot open directory ".$!;
  while(my $dir = readdir(DIR)){
    if($dir eq "."){
      next;
    }

    if($dir eq ".."){
      next;
    }

    if(-d $dirtolist."".$dir){
      #print "dir ".$dirtolist."".$dir."\n";
      #if($dir =~ /^C[0-9]+$/        ){
      push(@arrayToReturn,$dirtolist."".$dir);
      #}else{


    }
  }
  close(DIR);
  return sort @arrayToReturn;   # sorted: readdir() order depends on the filesystem, and seeds are handed out in this order
}


# The number of cycles of an ART quality profile: one pair of "." lines per
# cycle, the second field being the 0-based cycle.  0 if there is none.
sub profileLength{
  my ($pf) = @_;
  open(my $fh, "<", $pf) or die "Cannot open the quality profile ".$pf."\n";
  my $max = -1;
  while(my $line = <$fh>){
    if($line =~ /^\.\t(\d+)\t/){
      $max = $1 if($1 > $max);
    }
  }
  close($fh);
  return $max+1;
}

# The quality profile arguments of art_illumina and seqSim: the built-in
# profile of -ss, or the files of --profile-prefix.
sub qualityArgs{
  my ($sys, @files) = @_;
  if(@files){
    my $a = " -1 ".shq($files[0]);
    $a .= " -2 ".shq($files[1]) if(scalar(@files) > 1);
    return $a;
  }
  return " -ss ".$sys;
}

sub fileExists{
  my ($exeFile) = @_;

  if (!( -e $exeFile)) {
    die "Executable ".$exeFile." does not exist\n";
  }
}


sub isZipped{
  my ($fileToTest) = @_;
  if(runcmdReturnOutput("gzip -t ".shq($fileToTest)) eq "0"){
    return 1;
  }else{
    return 0;
  }
}


my @arraycwd=split("/",abs_path($0));
pop(@arraycwd);
my $pathdir = join("/",@arraycwd);

my $adptsim = $pathdir."/src/adptSim";
my $deamsim = $pathdir."/src/deamSim";
my $fragsim = $pathdir."/src/fragSim";
my $artprog = $pathdir."/art_src_MountRainier/art_illumina";
my $seqsimprog = $pathdir."/src/seqSim";

#The last stage, adapters + sequencing errors, is either adptSim followed by
#ART's art_illumina, or seqSim, which does both.  Which one is set by --sim
#below; their executables are checked once that is known.
my $sim;


fileExists($deamsim);
fileExists($fragsim);

my $fraglength=35;
my $numberOfFragments=1000;
my $comp = "0,0,1";
my $minsize=0;
my $maxsize=1000;
my $adapterF="AGATCGGAAGAGCACACGTCTGAACTCCAGTCACCGATTCGATCTCGTATGCCGTCTTCTGCTTG";
my $adapterR="AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATTT";
my $readlength=75;
my $distmis=1;

my $qs =0;
my $qs2=0;

#Sequencing indels are on by default, at the rates art_illumina was built with.
#--noindel switches them off, which is what gargammel produced before 1.1.5, as
#the rates were never actually applied due to a bug in art's set_rate().
my $noindel=0;

#Threads seqSim compresses its output files on (seqSim -t); the reads are the
#same whatever the number.  art_illumina has no such option.
my $threads=2;
my $threadsGiven;


sub usage
{
  print "Unknown option: @_\n" if ( @_ );
  print "\n\n
 This script is a wrapper to run the different programs to create
 a set of Illumina reads for ancient DNA from a set of fasta files
 representing the endogenous, the contaminant from the same species
 and the bacterial contamination.

\n\n usage:\t".$0." <options> [directory with fasta directories] \n\n".
" This directory should contain 3 directories:\n".
" \tbact/ The bacterial contamination\n".
" \tcont/ The contamination from the same species\n".
" \tendo/ The endogenous material\n".
" \n".

" Options:\n".

  "\t--comp [B,C,E]\t\t\t\tComposition of the final set in fraction \n".
  "\t\t\t\t\t\tthe 3 numbers represent the bacterial, contaminant and endogenous\n".
  "\t\t\t\t\t\tex: --comp 0.6,0.02,0.38 will result\n".
  "\t\t\t\t\t\tin 60% bacterial contamination while the rest will be from the same\n".
  "\t\t\t\t\t\tspecies 5% will be contamination and 95% will be endogenous\n".
  "\t\t\t\t\t\tDefault: --comp ".$comp."\n".
 "\t--mock\t\t\t\t\tDo nothing, just print the commands that will be run\n".
  "\t-o\t\t\t\t\tOutput prefix (default: [input dir]/simadna)\n".
  " Either specify:\n".
  "\t\t-n\t[number]\t\tGenerate [number] fragments (default: ".$numberOfFragments.")\n".
  "\t\t-c\t[coverage]\t\tEndogenous coverage\n".
  "\n".
  " Fragment selection\n".
  " ===================\n".

  " \t\t--misince\t[file]\t\tBase misincorporation for the endogenous fragments (default none)\n".
  " \t\t--misincc\t[file]\t\tBase misincorporation for the contaminant fragments (default none)\n".
  " \t\t--misincb\t[file]\t\tBase misincorporation for the bacterial fragments (default none)\n".
  " \t\t--distmis\t[dist]\t\tDistance to consider for base misincorporation (default ".$distmis.")\n".

  " \t\t\t\t\t\tthis file is obtained from mapDamage\n".
  "\n".
  " \tFragment size distribution: specify either one of the 3 possible options:
		-l\t[length]\t\tGenerate fragments of fixed length  (default: ".$fraglength.")
		-s\t[file]\t\t\tOpen file with size distribution (one fragment length per line)
		-f\t[file]\t\t\tOpen file with size frequency in the following format:
				     \t\tlength[TAB]freq	ex:
				     \t\t40	0.0525
				     \t\t41	0.0491
				     \t\t...

		Length options:
		\t--loc\t[file]\t\tLocation for lognormal distribution (default none)
		\t--scale\t[file]\t\tScale for lognormal distribution    (default none)\n\n".
  " \tFragment size limit:
		--minsize\t[length]\tMinimum fragments length (default: ".$minsize.")
                --maxsize\t[length]\tMaximum fragments length (default: ".$maxsize.")\n".
  "\n".
  " \tFragment methylation:
		--methyl\t\t\tAllow for lowercase C and G to denote
                \t\t\t\tmethylated cytosines on the + and - strand respectively
                \t\t\t\t(default: not used)\n".
  "\n".
  " Deamination\n".
  " ===================\n".
  " To add deamination to the bacterial and endogenous material,you can specify\n".
  " either one of these options:\n".

  "\t-mapdamage\t[mis.txt] [protocol]\tRead the miscorporation file [mis.txt]
                           	       \t\tproduced by mapDamage
		                       \t\t[protocol] can be either \"single\" or \"double\" (without quotes)
		                       \t\tSingle strand will have C->T damage on both ends
		                       \t\tDouble strand will have and C->T at the 5' end and G->A damage at the 3' end".
  "\n".
  "\t-matfile\t[matrix file prefix]\tRead the matrix file of substitutions
		                                Provide the prefix only, both files must end with
		                               	5.dat and 3.dat\n".


  "\t-damage\t\t[v,l,d,s]	  \tFor the Briggs et al. 2007 model
		                  \t\tThe parameters must be comma-separated e.g.: -damage 0.03,0.4,0.01,0.3
		                  \t\t\tv: nick frequency
		                  \t\t\tl: length of overhanging ends (geometric parameter)
		                  \t\t\td: prob. of deamination of Cs in double-stranded parts
		                  \t\t\ts: prob. of deamination of Cs in single-stranded parts\n".

  "\t-damagelegacy\t\t  \tUse the overhang and nick distributions used by gargammel
		                  \t\tup to version 1.1.4 for every -damage* option above.
		                  \t\tThose doubled the damage at the terminal positions;
		                  \t\tonly use this to reproduce older runs.\n".

  "\n".
  " Alternatively, you can specify these options independently for the endogenous (e), bacterial (b)\n".
  " and present-day human contaminant (c) using the following options:\n".

  "\t-mapdamagee\t[mis.txt] [protocol]\tEndogenous mapDamage misincorporation file\n".
  "\t-matfilee\t[matrix file prefix]\tEndogenous matrix file of substitutions\n".
  "\t-damagee\t[v,l,d,s]	  \tEndogenous Briggs parameters\n".

  "\t-mapdamageb\t[mis.txt] [protocol]\tBacterial mapDamage misincorporation file\n".
  "\t-matfileb\t[matrix file prefix]\tBacterial matrix file of substitutions\n".
  "\t-damageb\t[v,l,d,s]	  \tBacterial Briggs parameters\n".

  "\t-mapdamagec\t[mis.txt] [protocol]\tHuman contaminant mapDamage misincorporation file\n".
  "\t-matfilec\t[matrix file prefix]\tHuman contaminant matrix file of substitutions\n".
  "\t-damagecd\t[v,l,d,s]	  \tHuman contaminant Briggs parameters\n".

  "\n please note that if you do specify deamination for one source but not for another, no deamination will be added\n".

  "\n".
  " If using --methyl, you can also specify different matrix file for methylated\n".
  "\t-matfilenonmeth\t[matrix file prefix]\tRead the matrix file of substitutions for non-methylated Cs
		                            \tProvide the prefix only, both files must end with
		                            \t5.dat and 3.dat
   \t-matfilemeth\t[matrix file prefix]\tRead the matrix file of substitutions for methylated Cs
		                         \tProvide the prefix only, both files must end with
		                         \t5.dat and 3.data".

  "\n".
  " Adapter and sequencing\n".
  " ===================\n".
  "	-fa	[seq]			\tAdapter that is observed after the forward read (Default: ".substr($adapterF,0,10)."...)
	-sa	[seq]			\tAdapter that is observed after the reverse read (Default: ".substr($adapterR,0,10)."...)
	-rl	[length]		\tDesired read length  (Default: ".$readlength.")
	-se                             \tuse single-end sequencing (Default: paired-end)

                                        \tThe following options change the sequencing error rate, please note that positive factor
                                        \twill decrease the rate of such errors and a negative one will increase it.
        -qs     [factor]                \tIncrease error rate for forward reads by a factor of 1/(10^([factor]/10)) (Default: ".$qs.")
        -qs2    [factor]                \tIncrease error rate for reverse reads by a factor of 1/(10^([factor]/10)) (Default: ".$qs2.")
                                        \tWith --sim art, -qs and -qs2 are limited to 37 (art_illumina reads past its
                                        \tquality table above that); --sim seqsim accepts up to 93.

	--noindel                       \tDo not simulate sequencing insertions and deletions, only
	                                \tsubstitutions. art uses a per-base rate of 9e-5 (ins) and
	                                \t1.1e-4 (del) for the forward read, 1.5e-4 and 2.3e-4 for the
	                                \treverse one, which puts an indel in about 1.5% of 75bp reads.
	                                \tThose rates were not applied before gargammel 1.1.5, so use
	                                \tthis for output comparable with an earlier version.

	--sim   [seqsim|art]            \tWhat adds the adapters and simulates the sequencing:
	                                \t  seqsim src/seqSim, a native re-implementation of adptSim and
	                                \t         art_illumina that needs no ART (the default whenever
	                                \t         seqSim is built)
	                                \t  art    adptSim, then ART's art_illumina (built with 'make art');
	                                \t         given the same --seed it writes the same reads as seqsim,
	                                \t         except where seqsim uses a measured error model (-ss NOV6,
	                                \t         NOVX, AVTI, BGI5, G400, or --profile-prefix with an error model)

	--threads [int]                 \tThreads seqSim uses to compress each output file (seqSim -t; not with --sim art).
	                                \tIt also bounds how many fragSim/deamSim stages run at once: 1 runs them one after the
	                                \tother, 2 or more each damage stage alongside its fragSim stage. (Default: ".$threads.") The output is the same.

	--seed  [int]                   \tSeed the random number generators so that a run is exactly reproducible.
	                                \tEach sub-program (fragSim, deamSim, adptSim, art or seqSim) receives its own
	                                \tseed derived from this one. (Default: seeded from the clock)


	-ss     [system]                \tIllumina platform whose built-in ART quality profile to use, by
	                                \tthe shorthand in the left column; the parentheses give the
	                                \tlengths of its profiles, the longest being the longest read
	                                \tlength allowed (single- and paired-end alike):
\t\t\t\t\t\t   GA1  - GenomeAnalyzer I    (36bp, 44bp)
\t\t\t\t\t\t   GA2  - GenomeAnalyzer II   (50bp, 75bp)
\t\t\t\t\t\t   HS10 - HiSeq 1000          (100bp)
\t\t\t\t\t\t   HS20 - HiSeq 2000          (100bp)
\t\t\t\t\t\t   HS25 - HiSeq 2500          (125bp, 150bp) (Default)
\t\t\t\t\t\t   HSXn - HiSeqX PCR free     (150bp)
\t\t\t\t\t\t   HSXt - HiSeqX TruSeq       (150bp)
\t\t\t\t\t\t   MinS - MiniSeq TruSeq      (50bp, single-end only)
\t\t\t\t\t\t   MSv1 - MiSeq v1            (250bp)
\t\t\t\t\t\t   MSv3 - MiSeq v3            (250bp)
\t\t\t\t\t\t   NS50 - NextSeq 500 v2      (75bp)
\t\t\t\t\t\t   Measured with seqProf on Genome in a Bottle HG002, with their
\t\t\t\t\t\t   measured error model (substitution types, indel rates and
\t\t\t\t\t\t   lengths), which only --sim seqsim follows (see
\t\t\t\t\t\t   src/seqsim_profiles/README.md):
\t\t\t\t\t\t   NOV6 - NovaSeq 6000        (151bp)
\t\t\t\t\t\t   NOVX - NovaSeq X           (150bp)
\t\t\t\t\t\t   AVTI - Element AVITI       (150bp)
\t\t\t\t\t\t   BGI5 - BGISEQ-500          (100bp)
\t\t\t\t\t\t   G400 - DNBSEQ-G400         (150bp)
\t\t\t\t\t\t   If -rl is not given and the default read length is longer
\t\t\t\t\t\t   than the system allows, the longest it allows is used.

	--profile-prefix [prefix]       \tUse your own quality profiles instead of -ss: [prefix]R1.txt, and
	                                \t[prefix]R2.txt for paired-end reads, in ART's format, such as
	                                \tsrc/seqProf -o [prefix] writes them. Both --sim choices take them
	                                \t(art_illumina and seqSim -1/-2). The read length can be up to the
	                                \tlength of the profiles, which it is by default if that is shorter
	                                \tthan ".$readlength."bp. If [prefix]errmodel.txt (seqProf's error
	                                \tmodel) exists, --sim seqsim uses it (seqSim --errmodel).".

	  "\n\n".
  "\n\n".
#"  Output Options:\n".
#"  Input Options:\n".
"\n\n";
  exit;
}

my $uniq =0;

my $starttime = time;

my $coverage=undef;

my $help;
my $outputprefix;
my $compB;
my $compC;
my $compE;

my $filefragsize;
my $filefragfreqsize;
my $loc;
my $scale;
my $misince;
my $misincb;
my $misincc;


my @mapdamage;
my $matfile;
my $matfilenonmeth;
my $matfilemeth;

my $briggs;
my $damagelegacy = 0;

my @mapdamagee;
my $matfilee;
my $briggse;

my @mapdamageb;
my $matfileb;
my $briggsb;

my @mapdamagec;
my $matfilec;
my $briggsc;



my $se=0;
my $ss;
my $profileprefix;

my $fa;
my $sa;
my $rl;

my $methyl;
my $dirWithChr = $ARGV[$#ARGV];

usage() if ( @ARGV < 1 or
	     ! GetOptions('help|?' => \$help, 'mock' => \$mock, 'methyl' => \$methyl, 'uniq' => \$uniq, 'se' => \$se, 'ss=s' => \$ss, 'distmis=i' => \$distmis, 'misince=s' => \$misince,'misincb=s' => \$misincb,'misincc=s' => \$misincc, 'comp=s' => \$comp,'mapdamage=s{2}' => \@mapdamage, 'mapdamagee=s{2}' => \@mapdamagee, 'mapdamageb=s{2}' => \@mapdamageb, 'mapdamagec=s{2}' => \@mapdamagec,'matfile=s' => \$matfile, 'damage=s' => \$briggs, 'damagelegacy' => \$damagelegacy,'matfilee=s' => \$matfilee,'matfilenonmeth=s' => \$matfilenonmeth, ,'matfilemeth=s' => \$matfilemeth, 'damagee=s' => \$briggse,'matfileb=s' => \$matfileb, 'damageb=s' => \$briggsb,'matfilec=s' => \$matfilec, 'damagec=s' => \$briggsc,'o=s' => \$outputprefix, 'n=i' => \$numberOfFragments,'l=i' => \$fraglength, 's=s' => \$filefragsize, 'f=s' => \$filefragfreqsize, 'loc=s' => \$loc, 'fa=s' => \$fa, 'sa=s' => \$sa, 'rl=s' => \$rl, 'scale=s' => \$scale, 'c=f' => \$coverage, 'minsize=i' => \$minsize,'maxsize=i' => \$maxsize,'qs=i' => \$qs,'qs2=i' => \$qs2, 'seed=i' => \$seed, 'noindel' => \$noindel, 'sim=s' => \$sim, 'profile-prefix=s' => \$profileprefix, 'threads=i' => \$threadsGiven)
          or defined $help );

my $damageopt = $damagelegacy ? "-damagelegacy" : "-damage";

#--sim: seqsim is the default whenever seqSim is built, as it is by "make";
#art (adptSim + art_illumina, built by "make art") gives the same reads for the
#same --seed, and is used by default only when seqSim is missing.
if( !(defined $sim) ){
  if( (-e $seqsimprog) || !(-e $artprog) ){
    $sim = "seqsim";
  }else{
    $sim = "art";
  }
}
$sim = lc($sim);
if($sim eq "seqsim"){
  if( !(-e $seqsimprog) ){
    die "seqSim (".$seqsimprog.") is not built: run 'make' (or 'make -C src seqSim')\n";
  }
}elsif($sim eq "art"){
  fileExists($adptsim);
  if( !(-e $artprog) ){
    die "--sim art needs ART's art_illumina (".$artprog."), which 'make' does not build: run 'make art', or use --sim seqsim, which gives the same reads\n";
  }
  #art_illumina keeps 80 entries (0..79) for the error probability of each quality and
  #only clamps shifted qualities at 93, so a profile quality of up to 42 (the HiSeq X
  #profiles) shifted by more than 37 reads past the end of its table
  if( ($qs > 37) || ($qs2 > 37) ){
    die "-qs and -qs2 above 37 are not supported with --sim art (art_illumina reads past its quality table when a quality reaches 80); use --sim seqsim, which accepts up to 93\n";
  }
}else{
  die "--sim must be seqsim or art, not ".$sim."\n";
}

if( defined $threadsGiven ){
  if($threadsGiven < 1){
    die "--threads must be at least 1, not ".$threadsGiven."\n";
  }
  $threads = $threadsGiven;
  if($sim eq "art"){
    warn "--threads is ignored with --sim art: art_illumina compresses its output on one thread\n";
  }
}

if( defined $seed ){
  # gargammel.pl draws random numbers of its own -- to split the requested
  # number of fragments between the input files and to pick strands -- so the
  # wrapper has to be seeded as well as the programs it drives.
  srand( $seed );
}

# A custom quality profile (seqProf's output, or any ART profile) replaces
# the built-in one of -ss for both --sim choices: art_illumina and seqSim
# take it with -1/-2.
my @profilefiles;
my $profilelen;
if( defined $profileprefix ){
  if( defined $ss ){
    die "Please give either -ss or --profile-prefix, not both\n";
  }
}elsif( !(defined $ss) ){
  $ss = "HS25";
}

if( defined $fa ){
  $adapterF=uc($fa);
}

if( defined $sa ){
  $adapterR=uc($sa);
}

if( defined $rl ){
  $readlength=$rl;
}

if(index($adapterF, "N") != -1) {
  my $tempadapStr="";
  my @DNAalphabet = ("A","C","G","T");

  for(my $i=0;$i<length($adapterF);$i++){
    if(substr($adapterF,$i,1) eq "N"){
      $tempadapStr=$tempadapStr.$DNAalphabet[int(rand(4))];
    }else{
      $tempadapStr=$tempadapStr.substr($adapterF,$i,1);
    }
  }
  warn "WARNING: Unresolved bases found in forward adapter\n"."Replaced:\n".$adapterF."\nby random bases:\n".$tempadapStr."\n";
  $adapterF=$tempadapStr;
}

if(index($adapterR, "N") != -1) {
  my $tempadapStr="";
  my @DNAalphabet = ("A","C","G","T");

  for(my $i=0;$i<length($adapterR);$i++){
    if(substr($adapterR,$i,1) eq "N"){
      $tempadapStr=$tempadapStr.$DNAalphabet[int(rand(4))];
    }else{
      $tempadapStr=$tempadapStr.substr($adapterR,$i,1);
    }
  }
  warn "WARNING Unresolved bases found in reverse adapter\n"."Replaced:\n".$adapterR."\nby random bases:\n".$tempadapStr."\n";
  $adapterR=$tempadapStr;
}




# The sequencing systems art_illumina -ss and seqSim -ss know, with the length
# of their longest built-in profile.  Both take any read length up to it, for
# single- and paired-end reads alike, and use the shortest profile at least as
# long as the reads; MinS has a profile for the first read only.
my %ssmaxlen = ( "GA1"  =>  44, "GA2"  =>  75, "HS10" => 100, "HS20" => 100,
                 "HS25" => 150, "HSXn" => 150, "HSXt" => 150, "MinS" =>  50,
                 "MSv1" => 250, "MSv3" => 250, "NS50" =>  75,
                 "NOV6" => 151, "NOVX" => 150, "AVTI" => 150, "BGI5" => 100,
                 "G400" => 150 );
# The systems whose profiles were measured with seqProf on Genome in a Bottle
# data (src/seqsim_profiles/README.md) rather than taken from ART: their profile
# files, and the indel rates (-ir -dr -ir2 -dr2) measured in the same data.
# seqSim has them built in (-ss), with their measured error model; art_illumina
# does not know them, so with --sim art they are handed to it as -1/-2 files and
# explicit rates, which gives the same reads as seqSim -ss --art-errors for the
# same seed (art_illumina's error model, not the measured one).
my %seqprofsys = ( "NOV6" => [ "NovaSeq6000L151R1", "NovaSeq6000L151R2", "6.25e-06", "7.88e-06", "8.04e-06", "9.87e-06" ],
                   "NOVX" => [ "NovaSeqXL150R1",    "NovaSeqXL150R2",    "8.16e-06", "8.82e-06", "9.25e-06", "1.03e-05" ],
                   "AVTI" => [ "AVITIL150R1",       "AVITIL150R2",       "2.39e-06", "2.02e-06", "2.31e-06", "1.77e-06" ],
                   "BGI5" => [ "BGISEQ500L100R1",   "BGISEQ500L100R2",   "6.37e-06", "3.71e-06", "4.32e-06", "4.76e-06" ],
                   "G400" => [ "DNBSEQG400L150R1",  "DNBSEQG400L150R2",  "1.73e-05", "2.61e-05", "2.48e-05", "3.3e-05"  ] );
if( defined $profileprefix ){
  @profilefiles = ($profileprefix."R1.txt");
  push(@profilefiles, $profileprefix."R2.txt") if(!$se);
  foreach my $pf (@profilefiles){
    if( !(-e $pf) ){
      die "--profile-prefix ".$profileprefix.": the quality profile ".$pf." does not exist".($se ? "" : " (paired-end reads need R1 and R2)")."\n";
    }
    my $l = profileLength($pf);
    if($l == 0){
      die "--profile-prefix: ".$pf." is not an ART quality profile\n";
    }
    if( (defined $profilelen) && ($l != $profilelen) ){
      die "--profile-prefix: the profiles ".join(" and ", @profilefiles)." have different lengths\n";
    }
    $profilelen = $l;
  }
  if( !(defined $rl) && ($readlength > $profilelen) ){
    warn "Using a read length of ".$profilelen."bp, the length of the profiles of --profile-prefix (the default is ".$readlength."bp)\n";
    $readlength = $profilelen;
  }
  if ($readlength > $profilelen) {
    die "Read length ".$readlength." is greater than the length of the profiles of --profile-prefix (".$profilelen."bp)\n";
  }
}elsif( !(exists $ssmaxlen{$ss}) ){
  die "Invalid sequencing platform ".$ss.", use one of: ".join(" ", sort keys %ssmaxlen)."\n";
}
if( !(defined $profileprefix) && ($ss eq "MinS") && !$se ){
  die "The MinS (MiniSeq) profile is single-end only, use -se\n";
}
# The measured error model (substitution types, indel rates and lengths): seqSim
# has one built in for the systems above, and takes seqProf's
# [prefix]errmodel.txt with --errmodel.  art_illumina has no such model.
my $profileerrmodel;
if( (defined $profileprefix) && (-e $profileprefix."errmodel.txt") ){
  $profileerrmodel = $profileprefix."errmodel.txt";
}
if($sim eq "art"){
  my $why = "art_illumina draws substitutions uniformly over the three other bases and 1bp indels; use --sim seqsim for it";
  if( !(defined $profileprefix) && (exists $seqprofsys{$ss}) ){
    warn "WARNING: with --sim art the reads do not follow the measured error model of ".$ss." (".$why."). They are those of seqSim -ss ".$ss." --art-errors.\n";
  }
  if(defined $profileerrmodel){
    warn "WARNING: with --sim art the error model ".$profileerrmodel." is not used (".$why.")\n";
  }
}
if( !(defined $profileprefix) && !(defined $rl) && ($readlength > $ssmaxlen{$ss}) ){
  # the default read length is longer than this system's reads: use theirs
  warn "Using a read length of ".$ssmaxlen{$ss}."bp, the longest -ss ".$ss." allows (the default is ".$readlength."bp)\n";
  $readlength = $ssmaxlen{$ss};
}
if( !(defined $profileprefix) && ($readlength > $ssmaxlen{$ss}) ){
  die "Read length ".$readlength." is greater than the one allowed by the platform (".$ss.": ".$ssmaxlen{$ss}."bp)\n";
}

if( (defined $misince) ){
  if( !(-e $misince)){
    die "Endogenous misincorporation file does not exist\n";
  }
}

if( (defined $misincc) ){
  if( !(-e $misincc)){
    die "Contaminant misincorporation file does not exist\n";
  }
}

if( (defined $misincb) ){
  if( !(-e $misincb)){
    die "Bacterial misincorporation file does not exist\n";
  }
}

if( ($qs < -93) || ($qs > 93) ){
  die "Please enter an integer between -93 and 93 for qs\n";
}

if( ($qs2 < -93) || ($qs2 > 93) ){
  die "Please enter an integer between -93 and 93 for qs2\n";
}

if ($se) {
  if( ($qs2 != 0 ) ){
    die "Do not enter a value for -qs2 when using single-end\n";
  }
}

checkDeamParam($briggs, $matfile );
checkDeamParam($briggse,$matfilee);
checkDeamParam($briggsb,$matfileb);
checkDeamParam($briggsc,$matfilec);



if ( (defined $matfile          ) ||
     (defined $matfilenonmeth   ) ||
     (defined $matfilemeth      ) ||
     (defined $briggs           ) ||
     (@mapdamage ) ) {

  if ( (defined $matfilee) ||
       (defined $briggse )  ) {
    die "Specify either patterns for endogenous and bacterial using either -matfile or -damage but do not specify other parameters\n";
  }

  if ( (defined $matfileb) ||
       (defined $briggsb )  ) {
    die "Specify either patterns for endogenous and bacterial using either -matfile or -damage but do not specify other parameters\n";
  }

  if ( (defined $matfilec) ||
       (defined $briggsc )  ) {
    die "Specify either patterns for endogenous and bacterial using either -matfile or -damage but do not specify other parameters\n";
  }


  if(defined $matfile){
    $matfilee = $matfile;
    $matfileb = $matfile;
  }

  if(defined $briggs){
    $briggse = $briggs;
    $briggsb = $briggs;
  }

  if(defined $matfilenonmeth){
    if( not(defined $methyl) ){
      die "Must define --methyl for the fragment selection\n";
    }
  }

  if(defined $matfilemeth){
    if( not(defined $methyl) ){
      die "Must define --methyl for the fragment selection\n";
    }
  }

  if( (not(defined $matfilenonmeth) &&
       (   defined $matfilemeth) )
      ||
      (   (defined $matfilenonmeth) &&
       not(defined $matfilemeth) )){
    die "Must defined matrix file for both methylated and non-methylated";
  }

  if( (defined $matfilenonmeth) ||
      (defined $matfilemeth   )  ){

    if( (defined $matfilee) ||
	(defined $matfileb) ||
	(defined $matfilec)  ) {
      die "Cannot specify as of yet, different deamination profiles for the endogenous, bacterial, contaminant and methylation deamination\n";
    }

  }


  if(@mapdamage){
    @mapdamagee = @mapdamage;
    @mapdamageb = @mapdamage;
  }



}

if( defined $methyl ){
  if( not(defined $matfilenonmeth) ){
    die "Must define --matfilenonmeth if methylation is used\n";
  }
}

if( defined $methyl ){
  if( not(defined $matfilemeth) ){
    die "Must define --matfilemeth if methylation is used\n";
  }
}


















if( (defined $loc) &&
    !(defined $scale) ){
  die "Must specify both --loc and --scale, not just one";
}

if( !(defined $loc) &&
    (defined $scale) ){
  die "Must specify both --loc and --scale, not just one";
}

if( (defined $filefragsize) ){
  if($fraglength!=35){
    die "Cannot specify both -l and -s";
  }
}

if( (defined $filefragfreqsize) ){
  if($fraglength!=35){
    die "Cannot specify both -l and -f";
  }
}

if( (defined $filefragsize)     &&
    (defined $filefragfreqsize) ){
  die "Cannot specify both -s and -f";
}


my @arraycomp = split(",",$comp);
if($#arraycomp != 2){
  die "the --comp option must have 3 comma-delimited fields, found ".($#arraycomp+1);
}

if( (defined $coverage) &&
    $numberOfFragments!=1000){
  die "Must use the -c or -n but not both";
}



$compB=$arraycomp[0];
$compC=$arraycomp[1];
$compE=$arraycomp[2];
if(!looks_like_number($compB)){
  die "The --comp option must have 3 comma-delimited numbers";
}
if(!looks_like_number($compC)){
  die "The --comp option must have 3 comma-delimited numbers";
}
if(!looks_like_number($compE)){
  die "The --comp option must have 3 comma-delimited numbers";
}

if( ($compB+$compC+$compE) != 1){
  die "The --comp option must have 3 comma-delimited numbers that sum up to 1, current sum ".($compB+$compC+$compE);
}


if( (defined $coverage) && ($compE==0) ){
  die "Cannot use the endogenous coverage -c and not specify some level of endogenous content.";
}


if(substr($dirWithChr,length($dirWithChr)-1,1) ne "/"){
  $dirWithChr = $dirWithChr."/";
}

if( !(defined $outputprefix) ){
  $outputprefix = $dirWithChr."simadna";
}else{
}

=comment

my @arrayofdirs=listdir($dirWithChr);

@arrayofdirs=sort(@arrayofdirs);
if($#arrayofdirs != 2){
  die "The input directory must contain 3 directories:
 bact/
 endo/
 cont/
";
}

if($arrayofdirs[0] ne $dirWithChr."bact/" ||
   $arrayofdirs[1] ne $dirWithChr."cont/" ||
   $arrayofdirs[2] ne $dirWithChr."endo/" ){
  die "The input directory must contain 3 directories named:
 bact/
 endo/
 cont/
";
}

=cut

my $bactdir = $dirWithChr."bact/";
my $contdir = $dirWithChr."cont/";
my $endodir = $dirWithChr."endo/";

if( !(-d $bactdir) || !(-d $contdir) || !(-d $endodir)) {
  die "The input directory must contain 3 directories named:
 bact/
 endo/
 cont/
";
}


my @arrayofFilesbact = listdirFa(   $bactdir );
my @arrayofFilescont = listdirFa(   $contdir );
my @arrayofFilesendo = listdirFa(   $endodir );
my @arrayofCdirsendo = listdirCdir( $endodir );


my $sumB=0;
my $sumC=0;
my $sumE=0;

my @arrayofFilesbactSL;
my @arrayofFilesbactL;
my @arrayofFilesbactLfrac;
my @arrayofFilesbactToExtract;

my @arrayofFilesbactLFromList;
my @arrayofFilesbactLFromListW;
my @arrayofFilesbactLFromListB;
my @arrayofFilesbactLFromListP;
#maps an index in the bact/list arrays to the index of the same fasta in @arrayofFilesbact
#the former follows the order of the lines in bact/list, the latter the sorted order of the file names
my @arrayofFilesbactLFromListIdx;

if($compB>0){

  if($#arrayofFilesbact==-1){
    die "If you want bacterial contamination, please have at least one file in the bact/ directory\n";
  }

  if( !( -e $bactdir."/list" ) ){
    die "List file ".$bactdir."/list does not exist, this file must contain the list of files and their weight ex:
file1.fa\t0.3
file2.fa\t0.2
file3.fa\t0.15
file4.fa\t0.12
file5.fa\t0.1
file6.fa\t0.7
file7.fa\t0.5
\n";
  }else{
    my $sumWeight=0;
    open(FILE,$bactdir."/list");
    while(my $line = <FILE>){
      if($line =~ /^(\S+)\s+(\S+)$/){

	if(!looks_like_number($2)){
	  die "Cannot parse line from bacterial list: ".$bactdir."/list must be:\nfile\tweight(between 0 and 1)\nfound line:".$line;
	}
	push(@arrayofFilesbactLFromList, $1);
	push(@arrayofFilesbactLFromListB, 0);
	push(@arrayofFilesbactLFromListW,$2);
	$sumWeight+=$2;
      }else{
	die "Cannot parse line from bacterial list: ".$bactdir."/list line:".$line;
      }
    }
    close(FILE);

    if($sumWeight<0.99 || $sumWeight>1.01 ){
      die "Problem from bacterial list: ".$bactdir."/list sum is not 1, found: ".$sumWeight;
    }

  }

}

my $indexOfFafile=0;

foreach my $fafile (@arrayofFilesbact){
  print STDERR "Found bacterial contaminant file ".$fafile."\n";

  if(isZipped($fafile)){
    die "The following file ".$fafile." is zipped, please unzip it\n";
  }

  if(!(-f $fafile.".fai")){
    my $cmd = "samtools faidx ".shq($fafile);
    runcmdforce($cmd);
  }else{
    print STDERR "Found bacterial contaminant indx ".$fafile.".fai\n";
  }
  my $sumForFile=0;
  open(FILE,$fafile.".fai");
  while(my $line = <FILE>){
    if($line =~ /(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)/){
      $sumB+=$2;
      $sumForFile+=$2;
    }else{
      die "Cannot parse line from fasta index ".$fafile.".fai";
    }
  }
  close(FILE);

  my $foundInList=0;
  for(my $i=0;$i<=$#arrayofFilesbactLFromList;$i++){
    if($bactdir.$arrayofFilesbactLFromList[$i] eq $fafile){
      if($arrayofFilesbactLFromListB[$i] == 1){
	die "Fasta  ".$fafile." was found twice in the list";
      }
      $arrayofFilesbactLFromListB[$i]   = 1;
      $arrayofFilesbactLFromListIdx[$i] = $indexOfFafile;
      $foundInList=1;
    }
  }
  if($compB>0 && !$foundInList){
    print STDERR "WARNING: bacterial file ".$fafile." is not in ".$bactdir."list, it will receive no fragments\n";
  }


  push(@arrayofFilesbactL, $sumForFile);
  push(@arrayofFilesbactSL,$sumB);
  push(@arrayofFilesbactToExtract,0);
  $indexOfFafile++;
}


for(my $i=0;$i<=$#arrayofFilesbactLFromList;$i++){
  if($arrayofFilesbactLFromListB[$i] == 0){
    die "Fasta  ".$arrayofFilesbactLFromList[$i]." was not found in the directory but it was found in the list\n";
  }
}


my $sumOfListW=0;
push(@arrayofFilesbactLFromListP,$sumOfListW);

for(my $i=0;$i<=$#arrayofFilesbactLFromListW;$i++){
  #print $i."\t".$arrayofFilesbactLFromListW[$i]."\n";
  $sumOfListW += $arrayofFilesbactLFromListW[$i];
  push(@arrayofFilesbactLFromListP,$sumOfListW);
}




if($compC>0){
  if($#arrayofFilescont==-1){
    die "If you want contamination, please have at least one file in the cont/ directory\n";
  }
}

my @arrayofFilescontSL;
my @arrayofFilescontL;
my @arrayofFilescontLfrac;
my @arrayofFilescontToExtract;

foreach my $fafile (@arrayofFilescont){
  print STDERR "Found present-day human contamination file  ".$fafile."\n";


  if(isZipped($fafile)){
    die "The following file ".$fafile." is zipped, please unzip it\n";
  }


  if(!(-f $fafile.".fai")){
    my $cmd = "samtools faidx ".shq($fafile);
    runcmdforce($cmd);
  }else{
    print STDERR "Found present-day human contamination index ".$fafile.".fai\n";
  }
  my $sumForFile=0;
  open(FILE,$fafile.".fai");
  while(my $line = <FILE>){
    if($line =~ /(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)/){
      $sumC+=$2;
      $sumForFile+=$2;
    }else{
      die "Cannot parse line from fasta index ".$fafile.".fai";
    }
  }
  close(FILE);
  push(@arrayofFilescontL, $sumForFile);
  push(@arrayofFilescontSL,$sumC);
  push(@arrayofFilescontToExtract,0);
}

foreach my $s (@arrayofFilescontL){
  push( @arrayofFilescontLfrac, ($s/$sumC) );
}

my $diploidMode=0;

my $multiCellMode   =0;
my $multiCellModeMAX=0;

my @arrayOfEndoCellFasta;

if ($compE>0) {			#if we have endogenous material

  #my @arrayofFilesendo = listdirFa(   $endodir );
  #my @arrayofCdirsendo = listdirCdir( $endodir );
  my $cell0Dir;

  #
  #  MULTICELL MODE
  #
  if ( ($#arrayofCdirsendo) >= 0 ) {
    $multiCellMode = 1;
    if ( $#arrayofFilesendo != -1) {
      die "The endogenous directory ".$endodir." must directories called CX where X is 0...N without any other fasta files, found: ".($#arrayofFilesendo+1)." fasta files\n";
    }


    my $foundC0=0;
    my $foundCMAX=0;

    foreach my $dirCendo (@arrayofCdirsendo){

      if($dirCendo =~ /C(\d+)$/        ){
	if($1 > $foundCMAX){
	  $foundCMAX = $1;
	}
      }else{
	die "Directories ".$endodir." does not correspond to the pattern CX where X is 0...N, found: $dirCendo\n";
      }

      if($dirCendo =~ /C0$/){
	$foundC0=1;
      }

    }

    if(!$foundC0){
      die "Directories ".$endodir." does not correspond to the pattern CX where X is 0...N, must start with C0\n";
    }
    $multiCellModeMAX=$foundCMAX;

    for(my $cendoI=0;$cendoI<=$foundCMAX;$cendoI++){
      if( grep { $_ eq $endodir."C".$cendoI."" } @arrayofCdirsendo ){
	#fine
      }else{
	die "Missing directory ".$endodir."C".$cendoI."\n";
      }

      my @arrayofFilesendoCell = listdirFa(  $endodir."C".$cendoI."/");
      $arrayOfEndoCellFasta[ $cendoI ] = \@arrayofFilesendoCell;

      if ($cendoI == 0 ) {
	@arrayofFilesendo = @arrayofFilesendoCell;
	$cell0Dir = $endodir."C".$cendoI."/";
	if ( ($#arrayofFilesendoCell+1) == 1) {
	  $diploidMode=0;
	} else {
	  if ( ($#arrayofFilesendoCell+1) == 2) {
	    $diploidMode=1;
	  } else {
	    die "The endogenous directory must have 1 (haploid) or 2 (diploid) files, directory in question: ".($endodir."C".$cendoI).", found ".($#arrayofFilesendoCell+1)."\n";
	  }
	}
      }else{
	if($diploidMode == 0 ){
	  if ( ($#arrayofFilesendoCell+1) != 1) {
	    die "The endogenous directory must have all have 1 (haploid) or 2 (diploid) files, directory in question: ".($endodir."C".$cendoI).", found: ".($#arrayofFilesendoCell+1)."\n";
	  }
	}

	if($diploidMode == 1 ){
	  if ( ($#arrayofFilesendoCell+1) != 2) {
	    die "The endogenous directory must have all have 1 (haploid) or 2 (diploid) files, directory in question: ".($endodir."C".$cendoI).", found: ".($#arrayofFilesendoCell+1)."\n";
	  }
	}


      }
    }

    print STDERR  "Found ".($#arrayofCdirsendo+1)." directories: C[0..C".$foundCMAX."]\n";


  } else {
    #
    #  SINGLE CELL MODE
    #
    print STDERR  "Did not find multiple directories for the different cells therefore using ".($multiCellModeMAX+1)." cell\n";

    if ( ($#arrayofFilesendo+1) == 1) {
      $diploidMode=0;
    } else {
      if ( ($#arrayofFilesendo+1) == 2) {
	$diploidMode=1;
      } else {
	die "The endogenous directory must have 1 (haploid) or 2 (diploid) files, found: ".($#arrayofFilesendo+1)."";
      }
    }

  }

  foreach my $fafile (@arrayofFilesendo) {
    print STDERR "Found endogenous file  ".$fafile."\n";
    if (!(-f $fafile.".fai")) {
      my $cmd = "samtools faidx ".shq($fafile);
      runcmdforce($cmd);
    } else {
      print STDERR "Found endogenous index ".$fafile.".fai\n";
    }

    open(FILE,$fafile.".fai");
    while (my $line = <FILE>) {
      if ($line =~ /(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)/) {
	$sumE+=$2;
      } else {
	die "Cannot parse line from fasta index ".$fafile.".fai";
      }
    }
    close(FILE);
  }


  #comparing endogenous fai
  my @arrayofFilesendofai;
  if($multiCellMode){
    @arrayofFilesendofai = listdirFai( $cell0Dir );
  }else{
    @arrayofFilesendofai = listdirFai( $endodir );
  }

  if ($diploidMode) {
    if ( ($#arrayofFilesendofai+1) != 2) {
      die "The endogenous directory must have 2 fai files, found: ".($#arrayofFilesendofai+1)." files";
    }

    my @arrayFaiChr1;
    my @arrayFaiChr2;

    open(FILE,$arrayofFilesendofai[0]);
    while (my $line = <FILE>) {
      #              1       2       3       4       5
      if ($line =~ /(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)/) {
	push(@arrayFaiChr1,$1);
      } else {
	die "Cannot parse line from fasta index ".$arrayofFilesendofai[0].".fai";
      }
    }
    close(FILE);

    open(FILE,$arrayofFilesendofai[1]);
    while (my $line = <FILE>) {
      #              1       2       3       4       5
      if ($line =~ /(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)/) {
	push(@arrayFaiChr2,$1);
      } else {
	die "Cannot parse line from fasta index ".$arrayofFilesendofai[1].".fai";
      }
    }
    close(FILE);

    if ($#arrayFaiChr1 != $#arrayFaiChr2 ) {
      die "The endogenous directory must have 2 fai files, with the same chromosomes, one has ".$#arrayFaiChr1." while the other has ".$#arrayFaiChr2."\n";
    }

    for (my $i=0;$i<=$#arrayFaiChr1;$i++) {
      if ( $arrayFaiChr1[$i] ne $arrayFaiChr2[$i] ) {
	die "The endogenous directory must have 2 fai files, with the same chromosomes, one has ".$arrayFaiChr1[$i]." while the other has ".$arrayFaiChr2[$i]."\n";

      }
    }

  }


}

print STDERR "\nFound ".$sumB." bp bacterial, ".$sumC." bp contaminant, ".$sumE." bp endogenous\n";

my $averageSize;

if(defined $filefragfreqsize){
  my $num=0;
  my $sum=0;
  open(FILE,"gunzip -f -c ".$filefragfreqsize." | ");
  while(my $line = <FILE>){
    chomp($line);
    my @arr = split("\t",$line);
    if($#arr != 1){
      die "Line $line in $filefragfreqsize should have 2 tab-delimited fields\n";
    }
    $sum+=$arr[0]*$arr[1];
    $num+=$arr[1];
  }
  close(FILE);
  $averageSize=($sum/$num);
} else {
  if (defined $filefragsize) {
    my $num=0;
    my $sum=0;
    open(FILE,"gunzip -f -c ".$filefragsize." | ");
    while (my $line = <FILE>) {
      chomp($line);
      my @arr = split("\t",$line);
      if ($#arr != 0) {
	die "Line $line in file $filefragsize should have 1 tab-delimited fields\n";
      }

      $sum+=$line;
      $num++;
    }
    close(FILE);
    $averageSize=($sum/$num);

  } else {
    if (defined $loc) {
      $averageSize = exp( $loc+($scale**2)/2);
    } else {
      $averageSize = $fraglength;
    }
  }
}

print STDERR "Computed average size: ".$averageSize."bp\n";

my $numberOfFragmentsC;
my $numberOfFragmentsB;
my $numberOfFragmentsE;

#TODO if single end and averages size is less than read length
if(defined $coverage){
  my $sumEeffective=$sumE;
  my $sizeToUse=$averageSize;
  if ($se) {
    if( $readlength < $averageSize){
      print STDERR "The readlength (".$readlength."bp) is lesser than the average fragment size (".$averageSize."bp), using the read length to compute the number of fragments\n";
      $sizeToUse=$readlength;
    }
  }else{

    if( (2*$readlength) < $averageSize){
      print STDERR "The readlength (2x".$readlength."bp) is lesser than the average fragment size (".$averageSize."bp), using 2 x read length to compute the number of fragments\n";
      $sizeToUse=2*$readlength;
    }

  }

  if($diploidMode){
    $sumEeffective=$sumE/2;#if diploid, the sum is overestimated by 2.
  }
  $numberOfFragmentsE = int($coverage*($sumEeffective/$sizeToUse));
  $numberOfFragments  = int($numberOfFragmentsE/$compE);
  $numberOfFragmentsC = int($numberOfFragments * $compC/($compE+$compC+$compB));
  $numberOfFragmentsB = int($numberOfFragments * $compB/($compE+$compC+$compB));
}else{
  $numberOfFragmentsC = int($numberOfFragments*$compC);
  $numberOfFragmentsB = int($numberOfFragments*$compB);
  $numberOfFragmentsE = int($numberOfFragments*$compE);
}

$numberOfFragments =   $numberOfFragmentsE+$numberOfFragmentsC+$numberOfFragmentsB;


my $numberOfFragmentsE1=0;
my $numberOfFragmentsE2=0;

if($diploidMode){
  for(my $i=0;$i<$numberOfFragmentsE;$i++){
    if(rand()<0.5){
      $numberOfFragmentsE1++;
    }else{
      $numberOfFragmentsE2++;
    }
  }
}else{
  $numberOfFragmentsE1 = $numberOfFragmentsE;
  $numberOfFragmentsE2 = 0;
}








if($numberOfFragmentsB>0){
  print STDERR "\nSelecting bacterial genomes according to composition vector:\n";
  my $maxsizeFilename=0;

  for(my $i=0;$i<=$#arrayofFilesbactLFromList;$i++){
    if(length($arrayofFilesbactLFromList[$i])>$maxsizeFilename){
      $maxsizeFilename = length($arrayofFilesbactLFromList[$i]);
    }
  }
  for(my $i=0;$i<=$#arrayofFilesbactLFromList;$i++){
    print STDERR "P[".(' 'x($maxsizeFilename-length($arrayofFilesbactLFromList[$i]))).$arrayofFilesbactLFromList[$i]."] = ".$arrayofFilesbactLFromListW[$i]."\n";
  }

}

if (0) {
  for (my $i=0;$i<$numberOfFragmentsB;$i++) {
    my $randB=int(rand($sumB));

    for (my $j=0;$j<=$#arrayofFilesbactSL;$j++) {
      if ($randB<=$arrayofFilesbactSL[$j]) {
	$arrayofFilesbactToExtract[$j]++;
	last;
      }
    }
  }
} else {

  if ($numberOfFragmentsB>0) {
    my $digitfb= log($numberOfFragmentsB)/log(10) +1;
    for (my $i=0;$i<$numberOfFragmentsB;$i++) {
      if ($i!=0&&
	  ($i%100000)==0) {
	print  STDERR "selected ".sprintf("%".$digitfb."s",$i)." bacterial fragments\n";
      }

      #print  $i."\n";
      my $randP=rand();
      my $indexFound=-1;
      #print  $randP."\n";
      for (my $i=1;$i<=$#arrayofFilesbactLFromListP;$i++) {
	#print "prob ".$randP." ".$arrayofFilesbactLFromListP[$i-1]." ".$arrayofFilesbactLFromListP[$i];
	if ( ($arrayofFilesbactLFromListP[$i-1]<=$randP) &&
	     ($arrayofFilesbactLFromListP[$i]  >=$randP) ) {
	  $indexFound=$i-1;
	  #die;
	  last;
	}
      }

      if ($indexFound != -1) {
	#$indexFound indexes bact/list, @arrayofFilesbactToExtract indexes @arrayofFilesbact
	$arrayofFilesbactToExtract[ $arrayofFilesbactLFromListIdx[$indexFound] ]++;
      } else {
	$i--;			#restart iteration
	#die;
      }
    }
  }

}


print STDERR "We will generate: \n\n";
print STDERR "".$numberOfFragments."\ttotal fragments\n";
print STDERR "--------------------------------------------\n";
print STDERR "".$numberOfFragmentsE."\t(".sprintf("% .2f",100*$numberOfFragmentsE/$numberOfFragments)."%) "."\tendogenous fragments\n";

my @arrayFragForEachCell;
my @arrayFragForEachCellE1;
my @arrayFragForEachCellE2;

if($multiCellMode){

  for(my $i=0;$i<=$multiCellModeMAX;$i++){
    $arrayFragForEachCell[$i] = 0;
    $arrayFragForEachCellE1[$i] = 0;
    $arrayFragForEachCellE2[$i] = 0;
  }

  #force the first file to have a least a fragment
  if($numberOfFragmentsE>0){
    $arrayFragForEachCell[0]++;
  }

  for(my $i=0;$i<$numberOfFragmentsE;$i++){
    my $randB=int(rand($multiCellModeMAX+1));
    $arrayFragForEachCell[$randB]++;
  }

  my $digE = int(log($numberOfFragmentsE)/log(10))+2;

  if($numberOfFragmentsE>0){
    $arrayFragForEachCellE1[0] ++;
  }

  for(my $i=0;$i<=$multiCellModeMAX;$i++){
    if($diploidMode){
      for(my $j=0;$j<$arrayFragForEachCell[$i];$j++){
	if(rand()<0.5){
	  $arrayFragForEachCellE1[$i]++;
	}else{
	  $arrayFragForEachCellE2[$i]++;
	}
      }
    }else{
      $arrayFragForEachCellE1[$i] = $arrayFragForEachCell[$i];
      $arrayFragForEachCellE2[$i] = 0;
    }


    print STDERR "Will extract ".sprintf("%".$digE."d",$arrayFragForEachCell[$i])." from cell: ".$endodir."C".$i."/\t(".sprintf("% .2f",100*$arrayFragForEachCell[$i]/$numberOfFragmentsE)."%) "."\tendogenous fragments\n";
  }
  #die;
} else {

  if ($diploidMode) {
    print STDERR "".$numberOfFragmentsE1."\t(".sprintf("% .2f",100*$numberOfFragmentsE1/$numberOfFragments)."%) "."\tendogenous fragments from first  chr file: ".$arrayofFilesendo[0]."\n";
    print STDERR "".$numberOfFragmentsE2."\t(".sprintf("% .2f",100*$numberOfFragmentsE2/$numberOfFragments)."%) "."\tendogenous fragments from second chr file: ".$arrayofFilesendo[1]."\n";
  } else {
    #nothing to print
  }

}


print STDERR "--------------------------------------------\n";
print STDERR   "".$numberOfFragmentsC."\t(".sprintf("% .2f",100*$numberOfFragmentsC/$numberOfFragments)."%) "."\tcontaminant fragments\n";


for(my $i=0;$i<$numberOfFragmentsC;$i++){
  my $randC=int(rand($sumC));

  for(my $j=0;$j<=$#arrayofFilescontSL;$j++){
    if($randC<=$arrayofFilescontSL[$j]){
      $arrayofFilescontToExtract[$j]++;
      last;
    }
  }

}

for(my $i=0;$i<=$#arrayofFilescont;$i++){
  print STDERR "".$arrayofFilescontToExtract[$i]."\t(".sprintf("% .2f",100*$arrayofFilescontToExtract[$i]/$numberOfFragments)."%) "."\tcontaminant fragments from file: ".$arrayofFilescont[$i]."\n";
}

print STDERR "--------------------------------------------\n";
print STDERR "".$numberOfFragmentsB."\t(".sprintf("% .2f",100*$numberOfFragmentsB/$numberOfFragments)."%) "."\tbacterial fragments\n";
print STDERR "--------------------------------------------\n";


for(my $i=0;$i<=$#arrayofFilesbact;$i++){
  print STDERR "".$arrayofFilesbactToExtract[$i]."\t(".sprintf("% .2f",100*$arrayofFilesbactToExtract[$i]/$numberOfFragments)."%) "."\tbactaminant fragments from file: ".$arrayofFilesbact[$i]."\n";
}





########################
#                      #
#  Calling fragSim     #
#                      #
########################

#SELECTING ENDOGENOUS FRAGMENTS
if ($#arrayofFilesendo != -1 && $numberOfFragmentsE>0) {
  my $firstCmdFrag=1;
  if ($multiCellMode) {
  }else{
    $multiCellModeMAX=0;
  }

  for(my $i=0;$i<=$multiCellModeMAX;$i++) {
    if ($multiCellMode) {
      my @at_ = @{ $arrayOfEndoCellFasta[ $i ] };
      $numberOfFragmentsE1 = $arrayFragForEachCellE1[$i];
      $numberOfFragmentsE2 = $arrayFragForEachCellE2[$i];
      $arrayofFilesendo[0] =   $at_[0];
      if ($diploidMode) {
	$arrayofFilesendo[1] = $at_[1];
      }
    }

    if ($diploidMode) {
      my $cmd1="".shq($fragsim).seedArg("--seed")." -tag e1_".$i." -n ".$numberOfFragmentsE1;

      $cmd1 .= " -m ".$minsize." ";
      $cmd1 .= " -M ".$maxsize." ";

      if (defined $misince) {
	$cmd1 .= " --comp ".shq($misince)." ";
	$cmd1 .= " --dist ".$distmis." ";
      }

      if (defined $methyl) {
	$cmd1 .= " --case ";
      }


      if (defined $filefragsize) {
	$cmd1 .= " -s ".shq($filefragsize)." ";
      } else {
	if (defined $filefragfreqsize) {
	  $cmd1 .= " -f ".shq($filefragfreqsize)." ";
	} else {
	  if (defined $loc) {
	    $cmd1 .= " --loc ".shq($loc)." --scale ".shq($scale)." ";
	  } else {
	    $cmd1 .= " -l ".$fraglength;
	  }
	}
      }


      if($uniq){
	$cmd1 .= " -uniq ";
      }

      my $prod1 = $cmd1."  ".shq($arrayofFilesendo[0]); my $op1 = ($firstCmdFrag ? ">" : ">>"); $cmd1 = $prod1." |gzip ";
      if($firstCmdFrag){
	$cmd1 .= " > ";
	$firstCmdFrag=0;
      }else{
	$cmd1 .= " >> "
      }
      $cmd1 .= "  ".shq($outputprefix.".e.fa.gz")."";

      addFragJob("e", $cmd1, $prod1, $op1, $outputprefix.".e.fa.gz");

      my $cmd2="".shq($fragsim).seedArg("--seed")." -tag e2_".$i." -n ".$numberOfFragmentsE2;

      $cmd2 .= " -m ".$minsize." ";
      $cmd2 .= " -M ".$maxsize." ";

      if (defined $methyl) {
	$cmd2 .= " --case ";
      }

      if (defined $filefragsize) {
	$cmd2 .= " -s ".shq($filefragsize)." ";
      } else {
	if (defined $filefragfreqsize) {
	  $cmd2 .= " -f ".shq($filefragfreqsize)." ";
	} else {
	  if (defined $loc) {
	    $cmd2 .= " --loc ".shq($loc)." --scale ".shq($scale)." ";
	  } else {
	    $cmd2 .= " -l ".$fraglength." ";
	  }
	}
      }

      if($uniq){
	$cmd2 .= " -uniq ";
      }

      my $prod2 = $cmd2." ".shq($arrayofFilesendo[1]); $cmd2 = $prod2." |gzip >> ".shq($outputprefix.".e.fa.gz")."";
      addFragJob("e", $cmd2, $prod2, ">>", $outputprefix.".e.fa.gz");

      #haploid mode
    } else {

      my $cmd1="".shq($fragsim).seedArg("--seed")." -tag e -n ".$numberOfFragmentsE1;

      $cmd1 .= " -m ".$minsize." ";
      $cmd1 .= " -M ".$maxsize." ";



      if (defined $methyl) {
	$cmd1 .= " --case ";
      }




      if (defined $misince) {
	$cmd1 .= " --comp ".shq($misince)." ";
	$cmd1 .= " --dist ".$distmis." ";
      }

      if (defined $filefragsize) {
	$cmd1 .= " -s ".shq($filefragsize)." ";
      } else {
	if (defined $filefragfreqsize) {
	  $cmd1 .= " -f ".shq($filefragfreqsize)." ";
	} else {
	  if (defined $loc) {
	    $cmd1 .= " --loc ".shq($loc)." --scale ".shq($scale)." ";
	  } else {
	    $cmd1 .= " -l ".$fraglength." ";
	  }
	}
      }
      my $prod1 = $cmd1."  ".shq($arrayofFilesendo[0]); $cmd1 = $prod1." | gzip > ".shq($outputprefix.".e.fa.gz")."";
      addFragJob("e", $cmd1, $prod1, ">", $outputprefix.".e.fa.gz");

    }
  }				#end for each cell
} else {
  my $cmd1="touch ".shq($outputprefix.".e.fa.gz")."";
  addTouchJob("e", $cmd1, $outputprefix.".e.fa.gz");
}

#SELECTING CONTAMINANT FRAGMENTS
if ($#arrayofFilescont != -1 && $numberOfFragmentsC>0) {

  for (my $i=0;$i<=$#arrayofFilescont;$i++) {
    my $cmd1="".shq($fragsim).seedArg("--seed")." -tag c".($i+1)." -n ".$arrayofFilescontToExtract[$i];

    $cmd1 .= " -m ".$minsize." ";
    $cmd1 .= " -M ".$maxsize." ";

    if (defined $methyl) {
      $cmd1 .= " --case ";
    }

    if (defined $misincc) {
      $cmd1 .= " --comp ".shq($misincc)." ";
      $cmd1 .= " --dist ".$distmis." ";
    }

    if (defined $filefragsize) {
      $cmd1 .= " -s ".shq($filefragsize)." ";
    } else {
      if (defined $filefragfreqsize) {
	$cmd1 .= " -f ".shq($filefragfreqsize)." ";
      }else{
	if (defined $loc) {
	  $cmd1 .= " --loc ".shq($loc)." --scale ".shq($scale)." ";
	} else {
	  $cmd1 .= " -l ".$fraglength." ";
	}
      }
    }
    if($uniq){
      $cmd1 .= " -uniq ";
    }
    my $prod1 = $cmd1."  ".shq($arrayofFilescont[$i]); $cmd1 = $prod1." | gzip ";
    if($i==0){
      $cmd1 .= " >  ";
    }else{
      $cmd1 .= " >> ";
    }

    $cmd1.="".shq($outputprefix.".c.fa.gz")."";
    addFragJob("c", $cmd1, $prod1, ($i==0 ? ">" : ">>"), $outputprefix.".c.fa.gz");
  }
} else {
  my $cmd1="touch ".shq($outputprefix.".c.fa.gz")."";
  addTouchJob("c", $cmd1, $outputprefix.".c.fa.gz");
}

#SELECTING BACTERIAL FRAGMENTS
if ($#arrayofFilesbact != -1 && $numberOfFragmentsB>0) {
  for (my $i=0;$i<=$#arrayofFilesbact;$i++) {
    my $cmd1="".shq($fragsim).seedArg("--seed")." -tag b".($i+1)." -n ".$arrayofFilesbactToExtract[$i];

    $cmd1 .= " -m ".$minsize." ";
    $cmd1 .= " -M ".$maxsize." ";

    if (defined $methyl) {
      $cmd1 .= " --case ";
    }

    if (defined $misincb) {
      $cmd1 .= " --comp ".shq($misincb)." ";
    }

    if (defined $filefragsize) {
      $cmd1 .= " -s ".shq($filefragsize)." ";
    } else {
      if (defined $filefragfreqsize) {
	$cmd1 .= " -f ".shq($filefragfreqsize)." ";
      }else{
	if (defined $loc) {
	  $cmd1 .= " --loc ".shq($loc)." --scale ".shq($scale)." ";
	} else {
	  $cmd1 .= " -l ".$fraglength." ";
	}
      }
    }
    if($uniq){
      $cmd1 .= " -uniq ";
    }
    my $prod1 = $cmd1."  ".shq($arrayofFilesbact[$i]); $cmd1 = $prod1." | gzip ";
    if($i==0){
      $cmd1 .= " >  ";
    }else{
      $cmd1 .= " >> ";
    }
    $cmd1 .= " ".shq($outputprefix.".b.fa.gz")."";
    addFragJob("b", $cmd1, $prod1, ($i==0 ? ">" : ">>"), $outputprefix.".b.fa.gz");
  }
} else {
  my $cmd1="touch ".shq($outputprefix.".b.fa.gz")."";
  addTouchJob("b", $cmd1, $outputprefix.".b.fa.gz");
}


########################
#                      #
#  Calling deamSim     #
#                      #
########################
#endogenous
if( (defined $matfilenonmeth)
    ||
    (defined $matfilemeth)
    ||
    (defined $matfilee)
    ||
    (defined $briggse)
    ||
    (@mapdamagee) ){

  my $cmde="".shq($deamsim).seedArg("--seed")." ";
  if( (defined $matfilee) ){
    $cmde .= " -matfile ".shq($matfilee)." ";
  }

  if( (defined $matfilenonmeth) ){
    $cmde .= " -matfilenonmeth ".shq($matfilenonmeth)." ";
  }

  if( (defined $matfilemeth) ){
    $cmde .= " -matfilemeth    ".shq($matfilemeth)." ";
  }

  if( (defined $briggse) ){
    $cmde .= " ".$damageopt." ".shq($briggse)." ";
  }

  if( (@mapdamagee) ){
    $cmde .= " -mapdamage ".shq($mapdamagee[0])." ".shq($mapdamagee[1])." ";
  }

  my $pree = $cmde; $cmde.=" ".shq($outputprefix.".e.fa.gz")."  | gzip > ".shq($outputprefix."_d.fa.gz")."";
  addDeamJob("e", $cmde, $pree, ">", $outputprefix.".e.fa.gz", $outputprefix."_d.fa.gz");
}else{

  #no deamination on the endogenous
  my $cmde= "gzip -c -d  ".shq($outputprefix.".e.fa.gz")."  | gzip > ".shq($outputprefix."_d.fa.gz")."";
  addDeamJob("e", $cmde, undef, ">", $outputprefix.".e.fa.gz", $outputprefix."_d.fa.gz");

}


#bacteria
if( (defined $matfilenonmeth)
    ||
    (defined $matfilemeth)
    ||
    (defined $matfileb)
    ||
    (defined $briggsb)
    ||
    (@mapdamageb) ){

  my $cmdb="".shq($deamsim).seedArg("--seed")." ";
  if( (defined $matfileb) ){
    $cmdb .= " -matfile ".shq($matfileb)." ";
  }


  if( (defined $matfilenonmeth) ){
    $cmdb .= " -matfilenonmeth ".shq($matfilenonmeth)." ";
  }

  if( (defined $matfilemeth) ){
    $cmdb .= " -matfilemeth    ".shq($matfilemeth)." ";
  }

  if( (defined $briggsb) ){
    $cmdb .= " ".$damageopt." ".shq($briggsb)." ";
  }

  if( (@mapdamageb) ){
    $cmdb .= " -mapdamage ".shq($mapdamageb[0])." ".shq($mapdamageb[1])." ";
  }

  my $preb = $cmdb; $cmdb.=" ".shq($outputprefix.".b.fa.gz")."  |gzip >> ".shq($outputprefix."_d.fa.gz")."";
  addDeamJob("b", $cmdb, $preb, ">>", $outputprefix.".b.fa.gz", $outputprefix."_d.fa.gz");
}else{
  #no deamination on the bacteria
  my $cmdb= "gzip -c -d  ".shq($outputprefix.".b.fa.gz")."  | gzip >> ".shq($outputprefix."_d.fa.gz")."";
  addDeamJob("b", $cmdb, undef, ">>", $outputprefix.".b.fa.gz", $outputprefix."_d.fa.gz");
}










#human cont.
if( (defined $matfilenonmeth)
    ||
    (defined $matfilemeth)
    ||
    (defined $matfilec)
    ||
    (defined $briggsc)
    ||
    (@mapdamagec) ){

  my $cmdc="".shq($deamsim).seedArg("--seed")." ";
  if( (defined $matfilec) ){
    $cmdc .= " -matfile ".shq($matfilec)." ";
  }

  if( (defined $matfilenonmeth) ){
    $cmdc .= " -matfilenonmeth ".shq($matfilenonmeth)." ";
  }

  if( (defined $matfilemeth) ){
    $cmdc .= " -matfilemeth    ".shq($matfilemeth)." ";
  }

  if( (defined $briggsc) ){
    $cmdc .= " ".$damageopt." ".shq($briggsc)." ";
  }

  if( (@mapdamagec) ){
    $cmdc .= " -mapdamage ".shq($mapdamagec[0])." ".shq($mapdamagec[1])." ";
  }

  my $prec = $cmdc; $cmdc.=" ".shq($outputprefix.".c.fa.gz")."  |gzip >> ".shq($outputprefix."_d.fa.gz")."";
  addDeamJob("c", $cmdc, $prec, ">>", $outputprefix.".c.fa.gz", $outputprefix."_d.fa.gz");
}else{

  #no deamination on the contaminant
  my $cmdec= "gzip -c -d  ".shq($outputprefix.".c.fa.gz")."  | gzip >> ".shq($outputprefix."_d.fa.gz")."";
  addDeamJob("c", $cmdec, undef, ">>", $outputprefix.".c.fa.gz", $outputprefix."_d.fa.gz");

}
runFragDeamStages();   # runs the commands registered above
if($sim eq "art"){

########################
#                      #
#  Calling adptSim     #
#                      #
########################

my $cmdad =     "".shq($adptsim).seedArg("--seed")." ";
$cmdad   .= " -f ".shq($adapterF)." ";
$cmdad   .= " -s ".shq($adapterR)." ";
$cmdad   .= " -l ".shq($readlength)." ";
#The amplicons are written gzipped straight away: adptSim compresses a .gz
#destination itself and the art_illumina shipped with gargammel reads a gzipped
#reference, so the file never has to exist uncompressed and there is no gzip
#pass over it once art is done.
if($se){
  $cmdad .= " -arts ".shq($outputprefix."_a.fa.gz")."";
}else{
  $cmdad .= " -artp ".shq($outputprefix."_a.fa.gz")."";
}
$cmdad .= "  ".shq($outputprefix."_d.fa.gz")."";
runcmd($cmdad);

########################
#                      #
#  Calling     art     #
#                      #
########################

# art_illumina has no -ss for the systems profiled with seqProf: give it their
# files, and their indel rates unless --noindel zeroes them below.
my @artprofilefiles = @profilefiles;
my $artindels = "";
if( !@profilefiles && (exists $seqprofsys{$ss}) ){
  my @sp = @{ $seqprofsys{$ss} };
  @artprofilefiles = ($pathdir."/src/seqsim_profiles/".$sp[0].".txt");
  push(@artprofilefiles, $pathdir."/src/seqsim_profiles/".$sp[1].".txt") if(!$se);
  $artindels = " -ir ".$sp[2]." -dr ".$sp[3]." -ir2 ".$sp[4]." -dr2 ".$sp[5]." " if(!$noindel);
}
my $cmdsq="".shq($artprog).seedArg("-rs").qualityArgs($ss, @artprofilefiles)." -amp -na ".$artindels;
if($se){
  $cmdsq .= "    ";
}else{
  $cmdsq .= " -p ";
}
$cmdsq .= " -i ".shq($outputprefix."_a.fa.gz")." ";
$cmdsq .= " -l ".shq($readlength)." ";
$cmdsq .= " -c 1 ";
$cmdsq .= " -qs  ".$qs." ";
$cmdsq .= " -qs2 ".$qs2." ";

#Zeroing all four rates leaves substitutions as the only sequencing error,
#which is what gargammel produced up to 1.1.4.
if($noindel){
  $cmdsq .= " -ir 0 -dr 0 -ir2 0 -dr2 0 ";
}

#art compresses its own FASTQ output, so no separate gzip pass is needed.
#Level 4 rather than gzip's default of 6: on simulated reads 6 costs several
#times the compression time for about 8% off the file, which is a poor trade
#for output that is usually fed straight into a mapper.
$cmdsq .= " -gzl 4 ";
$cmdsq .= " -o ".shq($outputprefix."_s")."";
runcmd($cmdsq);

print STDERR "Amplicons handed to art available here: ".$outputprefix."_a.fa.gz\n";

}else{

########################
#                      #
#  Calling seqSim      #
#                      #
########################

#seqSim does what adptSim and art_illumina do above, from the damaged
#fragments directly, so no amplicon file is written.  It takes its two seeds
#in the order adptSim and art take theirs, so that for the same --seed both
#--sim choices give the same reads.
my $cmdss  = "".shq($seqsimprog).seedArg("--adptseed").seedArg("--seed").qualityArgs($ss, @profilefiles)." ";
if(defined $profileerrmodel){
  $cmdss .= " --errmodel ".shq($profileerrmodel)." ";
}
$cmdss .= " -f ".shq($adapterF)." ";
$cmdss .= " -s ".shq($adapterR)." ";
if(!$se){
  $cmdss .= " -p ";
}
$cmdss .= " -l ".shq($readlength)." ";
$cmdss .= " -c 1 ";
$cmdss .= " -qs  ".$qs." ";
$cmdss .= " -qs2 ".$qs2." ";
if($noindel){
  $cmdss .= " -ir 0 -dr 0 -ir2 0 -dr2 0 ";
}
$cmdss .= " -gzl 4 ";
$cmdss .= " -t ".$threads." ";
$cmdss .= " -o ".shq($outputprefix."_s")."";
$cmdss .= "  ".shq($outputprefix."_d.fa.gz")."";
runcmd($cmdss);

}

if($se){
  print STDERR "Single-end reads available here: ".$outputprefix."_s.fq.gz\n";
}else{
  print STDERR "Paired-end forward reads available here: ".$outputprefix."_s1.fq.gz\n";
  print STDERR "Paired-end reverse reads available here: ".$outputprefix."_s2.fq.gz\n";

}

print STDERR "Program finished successfully\n";



########################
#                      #
#  Running the fragSim #
#  and deamSim stages  #
#                      #
########################

# The subroutines below come after the main program so that every line above
# keeps its number, and with it every message that names one.
#
# The commands of the fragSim and deamSim stages are registered by the code
# above in the order in which they used to run one after the other, which
# fixes the seed each one is given, and runFragDeamStages() then runs them.
# Each one keeps "disp", the command as it is reported (and as --mock prints
# it), and "exec", what is actually run when that differs.  Two things make
# these stages faster without changing a byte of the files they write:
#
#  * When the .fa.gz of a group is a single gzip member, copying it into
#    _d.fa.gz (no damage for that group) is a plain copy instead of
#    "gzip -c -d X | gzip": that would recompress the very bytes gzip
#    compressed into X, with the same gzip at the same level, and gzip stores
#    neither a file name nor a time stamp when it compresses a pipe, so it
#    gives back X byte for byte.  That is the case when the last fragSim
#    command of the group truncated X and X is a plain file of its own (see
#    outputFilesOK()); otherwise the copy runs as before.
#
#  * With --threads 2 or more, the damage stage of a group runs alongside its
#    fragSim stage: tee hands the fragments to deamSim (or, to copy several
#    gzip members, to the gzip of the copy) as fragSim writes them, instead
#    of deamSim reading them back from the .fa.gz once that is complete.  The
#    two gzip passes, which take most of the time, then run at the same time.
#    That is at most 4 processes doing real work (fragSim, deamSim and the
#    two gzips; tee only copies), and one group at a time.  The groups run
#    in the order endogenous, bacterial, contaminant, the order in which they
#    are appended to _d.fa.gz.  The messages of the programs are held back
#    as needed and printed in the order of the sequential run, and a failing
#    command is reported by runcmd(), as before, once every command before it
#    in that order has been reported.
#
#    Signals are handled as they were when perl's system() ran the commands
#    one by one.  system() ignores SIGINT and SIGQUIT while a command runs,
#    which a key on the terminal sends to the command as well, so the command
#    dies and its failure is reported: here the commands are in process
#    groups of their own, which the terminal does not reach, so these two
#    signals are passed on to them and, if one of them fails, nothing more is
#    started and the first command that failed is reported, as in the
#    sequential run.  SIGTERM and SIGHUP end gargammel.pl: here they stop
#    the commands, remove the temporary directory, and end it by the same
#    signal, so that its exit status is the same.

# A fragSim command: $prod is fragSim alone, whose output goes through gzip
# to $out, with $op either ">" or ">>".
sub addFragJob{
  my ($grp, $disp, $prod, $op, $out) = @_;
  push(@{ $fragjobs{$grp} }, { disp => $disp, exec => $disp, prod => $prod, op => $op, out => $out });
}

# A group without fragments: an empty .fa.gz.
sub addTouchJob{
  my ($grp, $disp, $out) = @_;
  push(@{ $fragjobs{$grp} }, { disp => $disp, exec => $disp, touch => 1, out => $out });
}

# The damage stage of a group: $pre is the deamSim command without its input
# file, or undef for a copy of $in to $out.
sub addDeamJob{
  my ($grp, $disp, $pre, $op, $in, $out) = @_;
  $deamjob{$grp} = { disp => $disp, exec => $disp, pre => $pre, op => $op, in => $in, out => $out };
}

# Whether the output files of the fragSim and deamSim stages allow the plain
# copy and the concurrent run: each one must be a plain file that can be
# written, so that only a failure that cannot be foreseen stops the run
# halfway, and none of them may be a symbolic link, the same file as another
# one under another name, or one of the input fasta files.  It leaves $! and
# $? as they were, as the exit code of a later die depends on them.
sub outputFilesOK{
  my (@inputs) = @_;
  local $!;
  local $?;

  my %inputid;
  foreach my $f (@inputs){
    my @st = stat($f);
    $inputid{ $st[0].":".$st[1] } = 1 if(@st);
  }

  my %nameof;   # file id -> name
  foreach my $g ("e","b","c"){
    foreach my $o ($fragjobs{$g}[0]{out}, $deamjob{$g}{out}){
      return 0 if(-l $o);
      my $existed = (-e $o);
      if($existed){
	my @st = stat($o);
	return 0 if( !(-f $o) || !@st );
	my $id = $st[0].":".$st[1];
	return 0 if( $inputid{$id} || ( (defined $nameof{$id}) && ($nameof{$id} ne $o) ) );
	$nameof{$id} = $o;
      }
      open(my $fh, ">>", $o) or return 0;
      close($fh);
      unlink($o) if(!$existed);
    }
  }
  return 1;
}

# Whether tee can write to /dev/fd/3 and carry on when that pipe closes (-p),
# and deamSim can read /dev/stdin.  It leaves $! and $? as they were.
sub streamToolsOK{
  local $!;
  local $?;
  my @argstorun = ( "bash", "-c", "test -e /dev/stdin && tee -p /dev/fd/3 </dev/null >/dev/null 3>/dev/null 2>/dev/null" );
  return (system(@argstorun) == 0) ? 1 : 0;
}

sub runFragDeamStages{
  # every command, in the order of the sequential run
  my @order = ( @{ $fragjobs{"e"} }, @{ $fragjobs{"c"} }, @{ $fragjobs{"b"} },
                $deamjob{"e"}, $deamjob{"b"}, $deamjob{"c"} );
  for(my $i=0;$i<=$#order;$i++){
    $order[$i]{idx} = $i;
  }

  my @inputs = (@arrayofFilesbact, @arrayofFilescont, @arrayofFilesendo);
  foreach my $cellfiles (@arrayOfEndoCellFasta){
    push(@inputs, @{ $cellfiles }) if(defined $cellfiles);
  }
  my $filesok = ($mock != 1) && outputFilesOK(@inputs);

  # Every gzip warns when GZIP is set in the environment: then a copy keeps
  # its two gzip runs, so as to give the same messages.
  my $copyok = !(defined $ENV{"GZIP"});

  my %stream;
  foreach my $g ("e","b","c"){
    my @f = @{ $fragjobs{$g} };
    my $d = $deamjob{$g};
    next if($f[0]{touch});
    next if( !(defined $d->{pre}) && !$copyok );

    # The .fa.gz is a single gzip member when the last command that wrote
    # it truncated it, and it is still that when the copy reads it as long
    # as no other command writes to it under another name.
    if( !(defined $d->{pre}) && ($f[-1]{op} eq ">") && $filesok ){
      $d->{exec} = "cat ".shq($d->{in})." ".$d->{op}." ".shq($d->{out});
    }

    # The damage stage reads what the fragSim commands write only when the
    # first one creates the .fa.gz and the others append to it.
    if( ($f[0]{op} eq ">") && !(grep { $_->{op} ne ">>" } @f[1..$#f]) &&
	( (defined $d->{pre}) || (scalar(@f) > 1) ) ){
      $stream{$g} = 1;
      foreach my $j (@f){
	$j->{sexec} = $j->{prod}." | tee -p /dev/fd/3 | gzip ".$j->{op}." ".shq($j->{out});
      }
      if(defined $d->{pre}){
	$d->{sexec} = $d->{pre}." /dev/stdin | gzip ".$d->{op}." ".shq($d->{out});
      }else{
	$d->{sexec} = "gzip ".$d->{op}." ".shq($d->{out});
      }
    }
  }

  # which output files there were before this run
  my %existed;
  {
    local $!;
    foreach my $j (@order){
      $existed{ $j->{out} } = ( (-e $j->{out}) || (-l $j->{out}) ) ? 1 : 0;
    }
  }

  my $errdir;
  if( $filesok && ($threads >= 2) && %stream && streamToolsOK() ){
    local $!;
    $errdir = eval { File::Temp::tempdir("gargammel_XXXXXX", TMPDIR => 1, CLEANUP => 1) };
  }

  if(!(defined $errdir)){
    # one command after the other
    foreach my $j (@order){
      runcmd($j->{disp}, $j->{exec});
    }
    return;
  }

  my $errno  = $!+0;
  my $parent = $$;

  my %running;      # pid -> command
  my $cursor = 0;   # the first command whose messages are not all printed
  my $failed;       # the first command, in the sequential order, that failed
  my $interrupted;  # SIGINT or SIGQUIT was passed on to the running commands
  my $abandon;      # ... and made one fail: nothing more is started

  my %signum = ( INT  => POSIX::SIGINT(),  QUIT => POSIX::SIGQUIT(),
		 TERM => POSIX::SIGTERM(), HUP  => POSIX::SIGHUP() );
  my $sigset = POSIX::SigSet->new(values %signum);

  # sends $sig to every running command: its pipeline, in its process
  # group, or the command itself if it has not made that group yet
  my $signalall = sub {
    my ($sig) = @_;
    foreach my $pid (keys %running){
      kill($sig, -$pid) or kill($sig, $pid);
    }
  };

  my $killall = sub {
    my ($sig) = @_;
    $signalall->($sig);
    foreach my $pid (keys %running){
      waitpid($pid, 0);
      # the programs of the pipeline can outlive its shell for a moment, and
      # hold their messages file open
      for(my $t=0; ($t < 500) && kill(0, -$pid); $t++){
	sleep(0.01);
      }
    }
    %running = ();
  };

  # closes the messages files and removes the temporary directory (a file
  # still open on NFS would keep it from being removed)
  my $cleanup = sub {
    local $!;
    local $?;
    foreach my $j (@order){
      close(delete $j->{errfh}) if(defined $j->{errfh});
    }
    for(my $t=0; ($t < 20) && (-d $errdir); $t++){
      sleep(0.1) if($t > 0);
      File::Path::remove_tree($errdir, { error => \my $rmerr });
    }
  };

  my %oldsig;
  my $restoresig = sub {
    foreach my $sig (keys %oldsig){
      $SIG{$sig} = (defined $oldsig{$sig}) ? $oldsig{$sig} : 'DEFAULT';
    }
    %oldsig = ();
  };

  # stops everything and dies with $msg, with $! as it is
  my $fail = sub {
    my ($msg) = @_;
    my $e = $!+0;
    $killall->("TERM");
    $cleanup->();
    $restoresig->();
    $! = $e;
    die $msg;
  };

  my $reap = sub {
    while( (my $pid = waitpid(-1, POSIX::WNOHANG())) > 0 ){
      my $j = delete $running{$pid};
      next if(!(defined $j));
      $j->{status} = $?;
      $j->{done}   = 1;
      if( ($j->{status} != 0) && ( !(defined $failed) || ($j->{idx} < $failed) ) ){
	$failed = $j->{idx};
      }
    }
  };

  my $copyerr = sub {
    my ($j) = @_;
    my $buf;
    while( (my $n = sysread($j->{errfh}, $buf, 65536)) ){
      print STDERR $buf;
    }
  };

  # Prints what can be printed in the order of the sequential run, and
  # reports the first command that failed as runcmd() does.
  my $pump = sub {
    while($cursor <= $#order){
      my $j = $order[$cursor];
      if(!$j->{started}){
	last if(!$abandon);
	$cursor++;   # it will not run
	next;
      }
      if(!$j->{shown}){
	print STDERR "running cmd ". $j->{disp}."\n";
	$j->{shown} = 1;
      }
      $copyerr->($j);
      last if(!$j->{done});
      $copyerr->($j);
      close(delete $j->{errfh});
      if($j->{status} != 0){
	$killall->("TERM");
	# The sequential run stops here: remove the files that only the
	# commands after this one would have created.
	my %written;
	foreach my $k (@order[0..$j->{idx}]){
	  $written{ $k->{out} } = 1;
	}
	foreach my $o (keys %existed){
	  next if($existed{$o} || $written{$o});
	  local $!;
	  unlink($o);
	}
	$cleanup->();
	$restoresig->();
	$! = $errno;
	runcmd($j->{disp}, undef, $j->{status});
      }
      $cursor++;
    }
  };

  my $spawn = sub {
    my ($j, $cmd, $stdin, $fd3) = @_;
    my $errfile = $errdir."/".$j->{idx};
    open(my $ew, ">", $errfile) or $fail->("Cannot write to ".$errfile.": $!\n");
    my $er;
    if(!open($er, "<", $errfile)){
      my $e = $!+0;
      close($ew);
      $! = $e;
      $fail->("Cannot read ".$errfile.": $!\n");
    }
    # no signal handler may run in the child, nor in the parent before it
    # knows the child
    my $oldmask = POSIX::SigSet->new();
    POSIX::sigprocmask(POSIX::SIG_BLOCK(), $sigset, $oldmask);
    my $pid = fork();
    if(!(defined $pid)){
      my $e = $!+0;
      POSIX::sigprocmask(POSIX::SIG_SETMASK(), $oldmask);
      close($ew);
      close($er);
      $! = $e;
      $fail->("Cannot fork: $!\n");
    }
    if($pid == 0){
      foreach my $sig ("INT","QUIT","TERM","HUP","CHLD"){
	$SIG{$sig} = 'DEFAULT' if(ref($SIG{$sig}));
      }
      # its own process group, so that the whole pipeline can be stopped
      setpgrp(0, 0);
      POSIX::sigprocmask(POSIX::SIG_SETMASK(), $oldmask);
      # dup() gives descriptors that stay open across exec
      my @dups = ( [ POSIX::dup(fileno($ew)), 2 ] );
      push(@dups, [ POSIX::dup(fileno($stdin)), 0 ]) if(defined $stdin);
      push(@dups, [ POSIX::dup(fileno($fd3)),   3 ]) if(defined $fd3);
      foreach my $d (@dups){
	POSIX::dup2($d->[0], $d->[1]);
      }
      foreach my $d (@dups){
	POSIX::close($d->[0]) if(!(grep { $_->[1] == $d->[0] } @dups));
      }
      { no warnings 'exec'; exec("bash", "-c", $cmd); }
      POSIX::_exit(127);
    }
    close($ew);
    $j->{errfh}   = $er;
    $j->{started} = 1;
    $running{$pid} = $j;
    POSIX::sigprocmask(POSIX::SIG_SETMASK(), $oldmask);
  };

  my $waitfor = sub {
    my ($j) = @_;
    while(1){
      $reap->();
      $pump->();
      last if($j->{done});
      sleep(0.05);   # cut short by SIGCHLD
    }
  };

  # A command runs only if no command before it in the sequential order has
  # failed, as the sequential run stops there.  After SIGINT or SIGQUIT, it
  # waits for the running commands: if one failed, nothing more runs.
  my $drain = sub {
    return if(!$interrupted);
    while(%running){
      $reap->();
      $pump->();
      sleep(0.05) if(%running);
    }
    $interrupted = 0;
    $abandon = 1 if(defined $failed);
  };
  my $mayrun = sub {
    my ($j) = @_;
    $drain->();
    return 0 if($abandon);
    return ( !(defined $failed) || ($j->{idx} < $failed) );
  };

  # SIGINT and SIGQUIT go to the commands; SIGTERM and SIGHUP stop them, and
  # then this process, by the same signal.
  my $passon = sub {
    my ($sig) = @_;
    return if($$ != $parent);
    $interrupted = 1;
    $signalall->($sig);
  };
  my $stop = sub {
    my ($sig) = @_;
    return if($$ != $parent);
    $killall->($sig);
    $cleanup->();
    $restoresig->();
    $SIG{$sig} = 'DEFAULT';
    POSIX::sigprocmask(POSIX::SIG_UNBLOCK(), POSIX::SigSet->new($signum{$sig}));
    kill($sig, $$);
    POSIX::_exit(128 + $signum{$sig});
  };
  foreach my $sig ("INT","QUIT","TERM","HUP"){
    next if( (defined $SIG{$sig}) && ($SIG{$sig} eq 'IGNORE') );
    $oldsig{$sig} = $SIG{$sig};
    if( ($sig eq "INT") || ($sig eq "QUIT") ){
      $SIG{$sig} = sub { $passon->($sig); };
    }else{
      $SIG{$sig} = sub { $stop->($sig); };
    }
  }
  $oldsig{"CHLD"} = $SIG{"CHLD"};
  $SIG{"CHLD"} = sub { };

  foreach my $g ("e","b","c"){
    my @f = @{ $fragjobs{$g} };
    my $d = $deamjob{$g};
    if($stream{$g}){
      my ($r, $w);
      if($mayrun->($d)){
	pipe($r, $w) or $fail->("Cannot create a pipe: $!\n");
	$spawn->($d, $d->{sexec}, $r, undef);
	close($r);
      }else{
	open($w, ">", "/dev/null") or $fail->("Cannot open /dev/null: $!\n");
      }
      foreach my $j (@f){
	next if(!$mayrun->($j));
	$spawn->($j, $j->{sexec}, undef, $w);
	$waitfor->($j);
      }
      close($w);
      $waitfor->($d) if($d->{started});
    }else{
      foreach my $j (@f, $d){
	next if(!$mayrun->($j));
	$spawn->($j, $j->{exec}, undef, undef);
	$waitfor->($j);
      }
    }
  }
  # everything has run: print what is left, and report a failure
  $drain->();
  $pump->();

  $cleanup->();
  $restoresig->();
  $! = $errno;
  $? = 0;
}
