open(X, "<$ARGV[0]") or die "$!";

my @X_read_new;
my @X_read_quality_new;
my @X_buffer;

    while ($X_line = <X>){
      #print "$X_line";
      my $first_read;
      my $first_read_quality;
      my @X_read_new;
      my @X_read_quality_new;
      $X_line=~ s/\n|\r//;
      @X_buffer=split(/ /,$X_line);
      $X_read_string_Nr =length($X_buffer[5]);
      @X_read = split(//,$X_buffer[5]);
      @X_read_quality = split(//,$X_buffer[6]);
      $y=0;
      $z=0;
      for ($x=0;$x<$X_read_string_Nr;$x++){
        $first_read=$X_read[$x];
        $first_read_quality=$X_read_quality[$y];
	# +/- -- insertions/deletions, format e.g. +2AG (+, size of insertion, insertion sequence)
	if($first_read eq "+" or $first_read eq "-"){
          $nr=$X_read[$x+1];
          $first_read=$X_read[$x+$nr+2];
          $x=$x+$nr+2;
        }
        if($first_read ne "<" and $first_read ne ">" and $first_read ne "*" and $x < $X_read_string_Nr){
          @X_read_new[$z] = $first_read;
          @X_read_quality_new[$z] = $first_read_quality;
          $z++;
        }
        $y++;
      }
      $read=join("",@X_read_new);
      $read_quality=join("",@X_read_quality_new);
      $read_number=@X_read_new;
      print "$X_buffer[0]&$X_buffer[1]&$X_buffer[2]&$X_buffer[3]\t$read_number\t$read\t$read_quality\t$X_buffer[7]\n";
    }  


close(X);
