#!/usr/bin/env perl

use strict;
use warnings;
use FindBin;
use lib ("$FindBin::Bin/../lib");
use TiedHash;

my $usage = "\n\tusage: $0 fusion_annot_lib.idx geneA--geneB [...]\n\n"
    . "\tprints each key and its annotation (or '.' if none)\n\n";

my $idx_file = shift @ARGV or die $usage;
@ARGV or die $usage;

my $idx = new TiedHash( { use => $idx_file } );

foreach my $key (@ARGV) {
    my $val = $idx->get_value($key);
    unless (defined($val) && $val ne "") {
        ## gene-pair annotations are stored under <geneA--geneB>$;SIMPLE
        $val = $idx->get_value($key . $; . "SIMPLE");
    }
    print join("\t", $key, (defined($val) && $val ne "") ? $val : ".") . "\n";
}

exit(0);
