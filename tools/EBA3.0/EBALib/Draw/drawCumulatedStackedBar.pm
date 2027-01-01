# $Id$ Draw Cumulative Stack Bar
# Perl module for EBA EBALib::Draw::drawCumulatedStackedBar;
# Author: Jitendra Narayan <jnarayan81@gmail.com>
# Copyright (c) 2015 by Jitendra. All rights reserved.
# You may distribute this module under the same terms as Perl itself

##-------------------------------------------------------------------------##
## POD documentation - main docs before the code
##-------------------------------------------------------------------------##

=head1 NAME

EBALib::Draw::drawCumulatedStackedBar  - DESCRIPTION of Object

=head1 SYNOPSIS

Give standard usage here

=head1 DESCRIPTION

Describe the object here

=cut

=head1 CONTACT

Jitendra <jnarayan81@gmail.com>

=head1 APPENDIX

The rest of the documentation details each of the object methods.

=cut

##-------------------------------------------------------------------------##
## Let the code begin...
##-------------------------------------------------------------------------##


package EBALib::Draw::drawCumulatedStackedBar;

use strict;
use warnings;
#use Term::ANSIColor;

use Exporter;

our @EXPORT_OK = "drawStackBar";

sub drawStackBar {
my ($path, $resName, $num) = @_;
my $dir="$path/EBA_OutFiles";
#print "Generating cumulative bar chart for breaks and pseudobreaks.....\n";

		 opendir(DIR, $dir) or die $!;
   		 foreach my $file (sort readdir(DIR)) {
        		# We only want files
        		next unless (-f "$dir/$file");
        		# Use a regular expression to find files ending in .txt
        		next unless ($file =~ m/\.eba8$/); 
			my @new_file=split(/_/, $file);
				if ($new_file[0] ne "") { 
					my $InPutFile="$path/EBA_OutFiles/final_classify_reuse.eba8";
					my $OutPutFile= "$path/EBA_ImageFiles/Number_unique_reuse_EBRs_$resName.gif";
					my $OutPutFile2= "$path/EBA_ImageFiles/Number_unique_reuse_EBRs_$resName.data";
					my @resN=split(/\//, $path);
					drawStackBarChart($InPutFile, $OutPutFile, $OutPutFile2, $resN[-1], $num);

				}				
		  }
		closedir(DIR) or die "Can't close DIR: $!";
}


sub drawStackBarChart {

use strict;
use warnings;
#-use GD;
#-use GD::Text;
#-use GD::Graph::hbars;

my ($InPutFile, $OutPutFile, $OutPutFile2, $resN, $num)=@_;

#$InPutFile="final_classify_reuse.eba8";
#$OutPutFile="StackBarGraphFinal.gif";
#$OutPutFile2="StackBarGraphFinal.data";

my ($finalData_ref, $catColor_ref, $allSps_ref)=readData($InPutFile, $OutPutFile2, $resN);
my @finalData=@$finalData_ref;
my @catColor=@$catColor_ref;
my @allSps=@$allSps_ref; ## In this script the allSps is actually breaks and pseudobreaks

#create graph object for canvas 800 by 600 pixels
my $firstN=(900+($num*5)); my $secondN=(800+($num*5));

q^
my $my_graph = new GD::Graph::hbars($firstN,$secondN,1);
#set graph options required
#$my_graph->set_legend_font('verdana', 12);
#$my_graph->set_title_font('arial', 20);
$my_graph->set( 
	'title' => "No. unique and reuse EBRs per species and phylogenetic group ($resN Kbp)", #graph title
	'y_label' => 'No. EBRs', #y-axis label
	#'x_label' => 'Classification_Groups',
	'y_min_value' => 0, #the min value of y-axis, note set below 0 if negative values are required
	'y_tick_number' => 10, #y-axis scale increment
	#'tick_length' => 10,
	'y_label_skip' => 1, #label every other y-axis marker
	'line_width' => 2,
	'box_axis' => 1,
	'x_label_position' => .5,
	'y_label_position' => .5, 
	'shadow_depth' => 1,
	'bargroup_spacing' => 4,
	'accent_treshold' => 200, 
	't_margin'=> 20,
	'b_margin'=> 20, 
	'l_margin'=> 20, 
	'r_margin'=> 20,
	#'long_ticks' => 1, ## to add lines in background
	'y_long_ticks' => 1,
	#'show_values' => 1,
	'values_space' => 4, 
	#'borderclrs'=> 'black',
	#do not draw border around graph
	#width of lines
	'legend_spacing' => 5, #spacing between legend elements
	#'legend_placement' =>'RC', #put legend to the centre right of chart
	#'dclrs' => \@catColor, #reference to array of category colours for each line
	'dclrs' => [ qw( green lred yellow) ], ## Fix the color ... ## if uncertain added then all three color will work else only 2.
	'cumulate' => 'true', 	
	'transparent' => 0
	
)|| die "\nFailed to create cumulative bar chart: $my_graph->error()"; 

#set legend
$my_graph->set_legend(@allSps);
$my_graph->set_title_font(['verdana', 'arial', gdMediumBoldFont],16); 
$my_graph->set_x_label_font(['verdana', 'arial', gdMediumBoldFont],12); 
$my_graph->set_y_label_font(['verdana', 'arial', gdMediumBoldFont],12); 
$my_graph->set_x_axis_font(['verdana', 'arial', gdMediumBoldFont],12); 
$my_graph->set_y_axis_font(['verdana', 'arial', gdMediumBoldFont],12); 
$my_graph->set_legend_font(['verdana', 'arial', gdMediumBoldFont],12);

my $plot = $my_graph->plot(\@finalData);

open(IMG, ">$OutPutFile") || die ("\nFailed to save graph to file: $OutPutFile. $!");
print IMG $plot->gif();
close (IMG);

use Cwd;
my $currentdir= getcwd;
print "\nCreated a cumulated stacked bar graph for $resN Kb EBRs in $OutPutFile";

q^ if 0;
}

## Subroutines here --------------------------------------

sub readData {
my ($file, $file2, $resN)= @_;
my @allResolutions; my @allValues; my @allSpecies; my @decision;
open(FILE, "$file") || (warn "Can't open file $_\n");
      while (<FILE>) { 
	chomp;
	##if header file .. need to next
	my @tmp=split(/\t/, $_); 
	next if $. == 1; ## Header
	next if $tmp[5] eq "Uncertain"; ## No considering uncertain case
	push (@allValues, $_);
	my @nam=split(/\:/, $tmp[2]); 
	push (@allSpecies, "$nam[0]::$resN");
	push (@decision, $tmp[5]);
	
	}
close(FILE);

my @uniqSps=uniq(@allSpecies);
my @decisionUniq=uniq(@decision);
my @uniqSpecies = sort { $a cmp $b } @uniqSps;
my @finalData; my @finalData2; my @catColor; my @scores; my @all; my @uniqSpecies2;

foreach (@uniqSpecies) { my @mSps=split(/\:\:/, $_); $mSps[0]=~ s/_/ /ig; push (@uniqSpecies2, $mSps[0]);}
push (@finalData2, \@uniqSpecies2);
push (@finalData, \@uniqSpecies);
	foreach my $decision (@decisionUniq){
	foreach my $sps(@uniqSpecies) { 
		my $counter=0; 
		foreach my $val (@allValues) { 
			my @line=split(/\t/, $val);	
			my @name=split(/\:/, $line[2]);
			my @mySps=split(/\:\:/, $sps);
			if (($mySps[0] eq $name[0]) and ($line[5] eq $decision)) { $counter++; }
		}
	if($counter == 0) { $counter=undef;}
	push (@scores, $counter); 
	$counter=0; 
	}
	push (@scores, $decision); ## To add the name of species
	my ($rand, $rand2);
	LABEL: { ($rand, $rand2) = random_colors(); redo LABEL if ($rand2 eq "white"); }
	push (@catColor, $rand); #print @catColor;
	push(@finalData, [@scores]);
	push(@finalData2, [@scores]);	
	undef @scores;
}
print2d (\@finalData, $file2);
return (\@finalData2,\@catColor, \@decisionUniq); ## provided the breaks and pseudobreaks
}

##-------------------------------------------------------------
sub max {
    my ($max, @vars) = @_;
    for (@vars) {
        $max = $_ if $_ > $max;
    }
    return $max;
}

##--------------------------------------------------------------
sub random_colors {
    my ($r, $g, $b) = map { int rand 256 } 1 .. 3;

    my $lum = ($r * 0.3) + ($g * 0.59) + ($b * 0.11);

    my $bg = sprintf("#%02x%02x%02x", $r, $g, $b);
    my $fg = $lum < 128 ? "white" : "black";

    return ($bg, $fg);
}

##----------------------------------------------------------------
## to print any 2d array 
sub print2d {
my ($array2d_ref, $file2)=@_;
my @array2d=@$array2d_ref;

open OUTFILE, ">" , $file2 or die "$0: open $file2: $!";
open OUTFILE2, ">>" , "allCumData.tmp" or die "$0: open allCumData: $!";

#print "Print Using ForEach\n";
foreach my $row(@array2d){
   foreach my $val(@$row){
	no warnings;
      print OUTFILE "$val\t";
      print OUTFILE2 "$val\t";
   }
   print OUTFILE "\n";
   print OUTFILE2 "\n";
}
close OUTFILE or die "could not close file: $!\n";
close OUTFILE2 or die "could not close file: $!\n";
}

##-----------------------------------------------------------------
sub uniq { my %seen; return grep { !$seen{$_}++ } @_; }  # first-seen order (reproducible)

##------------------------------------------------------------------

1;

