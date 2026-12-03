use POSIX;
open(crosses, "<$ARGV[0]") or die "$!";

$strains=$ARGV[1];
$path=$ARGV[2];
$strains=~ s/;/\t/;
@label = split(/\t/,$strains);
$s1=$label[0];
$s2=$label[1];

my $read_quality_thresh=20;
my $SNP_info_1=0;
my $SNP_info_2=0;
my $SNP_info_3=0;
my $SNP_info_4=0;

print "chr\tSNP_pos\t$strains\tname\tfor_c1_${s1}x${s2}_${s1}_reads\tfor_c1_${s1}x${s2}_${s2}_reads\tfor_c2_${s1}x${s2}_${s1}_reads\tfor_c2_${s1}x${s2}_${s2}_reads\trev_c1_${s2}x${s1}_${s1}_reads\trev_c1_${s2}x${s1}_${s2}_reads\trev_c2_${s2}x${s1}_${s1}_reads\trev_c2_${s2}x${s1}_${s2}_reads\n";

while ($crosses_line = <crosses>) {
  $crosses_line=~ s/\n|\r//;
  $for_cross_1_strain1_read_count=0;
  $for_cross_1_strain2_read_count=0;
  $for_cross_2_strain1_read_count=0;
  $for_cross_2_strain2_read_count=0;
    
  $rev_cross_1_strain1_read_count=0;
  $rev_cross_1_strain2_read_count=0;
  $rev_cross_2_strain1_read_count=0;
  $rev_cross_2_strain2_read_count=0;
  $counter=4;
 
  my @line=split(/\t/,$crosses_line);
  $strain1_SNP=$line[2];
  $strain2_SNP=$line[3];
  $name=$line[4];

  if($line[5] ne "NA"){
    @for_cross_1_reads = split(//,$line[6]);
    $for_cross_1_anz_reads=@for_cross_1_reads; 
    @for_cross_1_readquality = split(//,$line[7]);
    $for_cross_1_readcount = $line[5];
	for ($x=0;$x<$for_cross_1_anz_reads;$x++){
      if(ord($for_cross_1_readquality[$x]) > $read_quality_thresh){
        if (uc($for_cross_1_reads[$x]) eq $strain1_SNP){
          $for_cross_1_strain1_read_count++;
        }
        if (uc($for_cross_1_reads[$x]) eq $strain2_SNP){
          $for_cross_1_strain2_read_count++;
        }
      }
    }
  }else {
    $for_cross_1_strain1_read_count="NA";
    $for_cross_1_strain2_read_count="NA";
    $counter--;
  }
  if($line[8] ne "NA"){
    @for_cross_2_reads = split(//,$line[9]);
    $for_cross_2_anz_reads=@for_cross_2_reads; 
    @for_cross_2_readquality = split(//,$line[10]);
    $for_cross_2_readcount = $line[8];
    for ($x=0;$x<$for_cross_2_anz_reads;$x++){
      if(ord($for_cross_2_readquality[$x]) > $read_quality_thresh){
        if (uc($for_cross_2_reads[$x]) eq $strain1_SNP){
          $for_cross_2_strain1_read_count++;
        }
        if (uc($for_cross_2_reads[$x]) eq $strain2_SNP){
          $for_cross_2_strain2_read_count++;
        }
      }
    }
  }else {
    $for_cross_2_strain1_read_count="NA";
    $for_cross_2_strain2_read_count="NA";
    $counter--;
  }    
  if($line[11] ne "NA"){
    @rev_cross_1_reads= split(//,$line[12]);
    $rev_cross_1_anz_reads=@rev_cross_1_reads;
    @rev_cross_1_readquality = split(//,$line[13]);
    $rev_cross_1_readcount = $line[11];
    
    for ($x=0;$x<$rev_cross_1_anz_reads;$x++){
      if(ord($rev_cross_1_readquality[$x]) > $read_quality_thresh){
        if (uc($rev_cross_1_reads[$x]) eq $strain1_SNP){
          $rev_cross_1_strain1_read_count++;
        }
        if (uc($rev_cross_1_reads[$x]) eq $strain2_SNP){
          $rev_cross_1_strain2_read_count++;
        }
      }
    }
  }else {
    $rev_cross_1_strain1_read_count="NA";
    $rev_cross_1_strain2_read_count="NA";
    $counter--;
  }
  if($line[14] ne "NA"){
    @rev_cross_2_reads= split(//,$line[15]);
    $rev_cross_2_anz_reads=@rev_cross_2_reads;
    @rev_cross_2_readquality = split(//,$line[16]);
    $rev_cross_2_readcount = $line[14];
    
    for ($x=0;$x<$rev_cross_2_anz_reads;$x++){
      if(ord($rev_cross_2_readquality[$x]) > $read_quality_thresh){
        if (uc($rev_cross_2_reads[$x]) eq $strain1_SNP){
          $rev_cross_2_strain1_read_count++;
        }
        if (uc($rev_cross_2_reads[$x]) eq $strain2_SNP){
          $rev_cross_2_strain2_read_count++;
        }
      }
    }
  }else {
    $rev_cross_2_strain1_read_count="NA";
    $rev_cross_2_strain2_read_count="NA";
    $counter--;
  }
  
  if ($counter == 1) {$SNP_info_1++;}
  if ($counter == 2) {$SNP_info_2++;}
  if ($counter == 3) {$SNP_info_3++;}
  if ($counter == 4) {$SNP_info_4++;}
  	
$sum=$for_cross_1_strain1_read_count+$for_cross_1_strain2_read_count+$for_cross_2_strain1_read_count+$for_cross_2_strain2_read_count+$rev_cross_1_strain1_read_count+$rev_cross_1_strain2_read_count+$rev_cross_2_strain1_read_count+$rev_cross_2_strain2_read_count;
  
if($sum>0){print "chr$line[0]\t$line[1]\t$strain1_SNP\t$strain2_SNP\t$name\t$for_cross_1_strain1_read_count\t$for_cross_1_strain2_read_count\t$for_cross_2_strain1_read_count\t$for_cross_2_strain2_read_count\t$rev_cross_1_strain1_read_count\t$rev_cross_1_strain2_read_count\t$rev_cross_2_strain1_read_count\t$rev_cross_2_strain2_read_count\n";}
}

open(my $summary, '>>', $path) or die "Could not open file '$filename' $!";
print $summary "Covered SNPs present in 1 of the 4 crosses:\t$SNP_info_1\n";
print $summary "Covered SNPs present in 2 of the 4 crosses:\t$SNP_info_2\n";
print $summary "Covered SNPs present in 3 of the 4 crosses:\t$SNP_info_3\n";
print $summary "Covered SNPs present in 4 of the 4 crosses:\t$SNP_info_4\n";
close $summary;

close $crosses;




    
    
    
    