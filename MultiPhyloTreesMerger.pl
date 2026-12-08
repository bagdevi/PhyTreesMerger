#!/usr/bin/env perl
#==============================================================================
# tree_merger_multi.pl  -  merge branch-support values of ANY NUMBER of
#                          phylogenetic trees onto the topology of the first tree.
#
# USAGE
#   perl tree_merger_multi.pl [options] JOB_ID TREE1 TREE2 [TREE3 ...]
#   perl tree_merger_multi.pl [options] JOB_ID DIRECTORY
#
#   JOB_ID     any string (e.g. a random job id); it names the output files.
#   TREE1 ...  two or more tree files. The FIRST one is the primary tree: the
#              output keeps its topology, and the support values of all other
#              trees are merged onto it.
#   DIRECTORY  instead of listing files: every file inside the directory is
#              used (sub-directories and hidden files are ignored). The files
#              are sorted by name ("tree2" before "tree10"), and the first
#              one is the primary tree. Use --primary to pick another one.
#   Files and directories can also be mixed; they are used in the order given.
#
#   Each input file may be plain Newick or NEXUS (a TRANSLATE table is honoured).
#   If a file holds several trees, the first one is used (with a warning).
#   In directory mode, a file that is not a tree (a log file, a picture, ...)
#   is skipped with a warning; use --strict to stop with an error instead.
#
# WHAT IT DOES
#   * The output tree is the PRIMARY tree: same topology, same branch lengths,
#     same rooting.
#   * Every internal branch of the primary tree is compared with the other
#     trees as an unrooted BIPARTITION (split) of the taxa. Trees that are
#     rooted differently, or not rooted at all, still match correctly.
#   * If the taxon sets differ, splits are compared on the taxa the trees
#     share (a warning lists how many taxa were not shared).
#   * Supports between 0 and 1 (posterior probabilities, aLRT) are put on a
#     0-100 scale automatically, per tree, so all trees are comparable.
#   * Each internal node gets a combined label, e.g.   098/100/065/087
#     The first number is the primary tree, then the other trees in the order
#     they were given (the order is also printed when the script runs).
#     Two different placeholders say why a value is missing:
#         ---   the clade is NOT in that tree (the tree has another topology)
#         n-a   the clade IS in that tree, but the tree gives no support value
#     e.g.  087/---/n-a/100
#     (If the primary tree itself has no value at a node, the first position
#      shows n-a, because that clade is in the primary tree by definition.)
#     Both texts can be changed with --absent and --novalue.
#
# OUTPUT  (JOB_ID = first argument)
#   JOB_ID.merged.tree  Newick tree with the combined labels; opens in FigTree,
#                       iTOL, Dendroscope, ETE, ape (read.tree), Bio.Phylo, etc.
#   JOB_ID.merged.nex   NEXUS version for FigTree: each node also carries the
#                       separate values as annotations (primary, tree2, tree3,
#                       ..., combined), so FigTree can show any one of them or
#                       colour branches by them. The header lists which file
#                       each name stands for.
#   JOB_ID.merged.tsv   Table: one row per internal node with each tree's
#                       support (columns are named after the input files),
#                       whether the clade was found, and its taxa.
#
# EXAMPLES
#   perl tree_merger_multi.pl x7Kq2pZ raxml.nwk mrbayes.nwk fastme.nwk iqtree.nwk
#   perl tree_merger_multi.pl x7Kq2pZ /path/to/trees/
#   perl tree_merger_multi.pl --primary raxml.nwk x7Kq2pZ /path/to/trees/
#   perl tree_merger_multi.pl --match '*.nwk' x7Kq2pZ /path/to/trees/
#   -> x7Kq2pZ.merged.tree  x7Kq2pZ.merged.nex  x7Kq2pZ.merged.tsv
#
# OPTIONS
#       --absent STR    text for "clade not found in this tree"      (default: ---)
#       --novalue STR   text for "clade found, but no support value" (default: n-a)
#   -m, --missing STR   old name of --absent
#       --primary FILE  use this file (name or path, must be one of the inputs)
#                       as the primary tree instead of the first one
#       --match PATTERN directory mode: only use files whose name matches the
#                       pattern, e.g. '*.nwk'  (* and ? work as in the shell)
#       --strict        directory mode: stop if a file cannot be read as a tree
#                       (default: skip it with a warning)
#       --sep STR       separator between values (default: /)
#       --spaces        put spaces around the separator: 098 / 100 / 065
#                       (the label is then quoted, which is valid Newick)
#       --pad N         zero-pad values to N digits (default 3; 0 = no padding)
#       --scale MODE    auto (default): a tree whose supports are all <= 1 is
#                       multiplied by 100;  none: use values as they are
#       --pick WHICH    for labels holding several numbers, e.g. IQ-TREE
#                       "85.3/97" (SH-aLRT/UFBoot): first (default), last, or N
#       --format FMT    label (default) or digits = a code of 3 digits per tree
#                       (098100065; both missing cases = 000)
#   -h, --help          show this help
#
# Needs only core Perl (5.10 or newer); no CPAN modules.
#==============================================================================
use strict;
use warnings;
no warnings 'recursion';
use Getopt::Long qw(GetOptions);
use File::Basename qw(basename);
use File::Spec;
use Cwd qw(getcwd abs_path);

#--------------------------------------------------------------- debug log
# Every run appends to /tmp/tree_merger_multi_<user>.log (one file per user, e.g.
# /tmp/tree_merger_multi_www-data.log): who ran it, from which folder, with which
# arguments, any error, and where the outputs were written. Useful when the
# script is called from a web page, which hides errors.
# Set $LOG_ON to 0 to switch it off.
our $LOG_ON = 1;
our $LOGFH;
my $user = getpwuid($<) || $<;
(my $safeuser = $user) =~ s/[^\w.-]/_/g;
if ($LOG_ON && open($LOGFH, '>>', "/tmp/tree_merger_multi_$safeuser.log")) {
    my $old = select($LOGFH); $| = 1; select($old);
    print $LOGFH "\n=== " . localtime() . "  pid $$\n"
        . "user: $user\nperl: $^X ($])\ncwd:  " . (getcwd() // '?') . "\n"
        . "args: " . join(' ', map { "'$_'" } @ARGV) . " (" . scalar(@ARGV) . " arguments)\n";
    $SIG{__DIE__}  = sub { print $LOGFH "DIED: $_[0]" unless $^S; };
    $SIG{__WARN__} = sub { print $LOGFH "warn: $_[0]"; print STDERR $_[0]; };
}
sub logmsg { print $LOGFH @_ if $LOGFH }
sub note   { print STDERR @_; logmsg(@_) }

my %opt = (
    absent => '---', novalue => 'n-a', primary => undef, match => undef, strict => 0, sep => '/', spaces => 0, pad => 3,
    scale => 'auto', pick => 'first', format => 'label', help => 0,
);
GetOptions(
    'absent|missing|m=s' => \$opt{absent},
    'novalue=s'   => \$opt{novalue},
    'primary=s'   => \$opt{primary},
    'match=s'     => \$opt{match},
    'strict!'     => \$opt{strict},
    'sep=s'       => \$opt{sep},
    'spaces!'     => \$opt{spaces},
    'pad=i'       => \$opt{pad},
    'scale=s'     => \$opt{scale},
    'pick=s'      => \$opt{pick},
    'format=s'    => \$opt{format},
    'help|h'      => \$opt{help},
) or usage(1);
usage(0) if $opt{help};
unless (@ARGV >= 2) {
    logmsg("DIED: too few arguments (" . scalar(@ARGV) . "); need JOB_ID and a directory or 2 or more tree files\n");
    usage(1);
}

my $job = shift @ARGV;
die "ERROR: the first argument (job id) is empty\n" unless length $job && $job =~ /\S/;
die "ERROR: the first argument '$job' is a directory; it must be the job id string.\n"
    . "       Usage: perl tree_merger_multi.pl [options] JOB_ID TREE1 TREE2 [TREE3 ...]\n"
    . "          or: perl tree_merger_multi.pl [options] JOB_ID DIRECTORY\n" if -d $job;
die "ERROR: the first argument '$job' looks like a tree file; it must be the job id string.\n"
    . "       Usage: perl tree_merger_multi.pl [options] JOB_ID TREE1 TREE2 [TREE3 ...]\n"
    . "          or: perl tree_merger_multi.pl [options] JOB_ID DIRECTORY\n"
    if -f $job && $job =~ /\.(nwk|newick|tre|tree|treefile|nex|nexus|con\.tre)$/i;
my $prefix = "$job.merged";

die "--format must be 'label' or 'digits'\n" unless $opt{format} =~ /^(label|digits)$/;
die "--scale must be 'auto' or 'none'\n"     unless $opt{scale}  =~ /^(auto|none)$/;
die "--pick must be 'first', 'last' or a number\n" unless $opt{pick} =~ /^(first|last|[1-9]\d*)$/;
die "--pad must be 0 or more\n" if $opt{pad} < 0;
for my $k (qw(absent novalue)) {
    die "--$k must not be empty\n" unless defined $opt{$k} && length $opt{$k};
    die "--$k must not contain a double quote, a tab or a line break\n" if $opt{$k} =~ /["\t\r\n]/;
}

my $NUM = qr/[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?/;

#------------------------------------------------- collect the input files
# Files are used as given; a directory is replaced by the files inside it.
my %is_output = map { File::Spec->rel2abs("$prefix.$_") => 1 } qw(tree nex tsv);
my (@inputs, %seen);                      # @inputs: [ path, came_from_directory ]
for my $arg (@ARGV) {
    my @cand;
    if (-d $arg) {
        opendir(my $dh, $arg) or die "ERROR: cannot read directory '$arg': $!\n";
        my @names = grep { !/^\./ && -f "$arg/$_" } readdir $dh;
        closedir $dh;
        if (defined $opt{match}) { my $re = glob2re($opt{match}); @names = grep { $_ =~ $re } @names; }
        die "ERROR: no files found in directory '$arg'"
            . (defined $opt{match} ? " matching '$opt{match}'" : '') . "\n" unless @names;
        @cand = map { [ ($arg =~ m{/$} ? "$arg$_" : "$arg/$_"), 1 ] } sort { natcmp($a, $b) } @names;
    } elsif (-f $arg) {
        @cand = ([ $arg, 0 ]);
    } else {
        die "ERROR: '$arg' is neither a file nor a directory.\n";
    }
    for my $c (@cand) {
        if ($is_output{ File::Spec->rel2abs($c->[0]) }) {
            print STDERR "NOTE: ignoring '$c->[0]' (it is an output file of this run).\n"; next;
        }
        my $ab = abs_path($c->[0]) // $c->[0];
        if ($seen{$ab}++) { print STDERR "WARNING: '$c->[0]' was given more than once; using it once.\n"; next; }
        push @inputs, $c;
    }
}
if (defined $opt{primary}) {
    my ($i) = grep {
        my $p = $inputs[$_][0];
        $p eq $opt{primary} || basename($p) eq $opt{primary}
            || (abs_path($p) // '') eq (abs_path($opt{primary}) // "\0")
    } 0 .. $#inputs;
    die "ERROR: --primary '$opt{primary}' is not one of the input files:\n"
        . join('', map { "   $_->[0]\n" } @inputs) unless defined $i;
    unshift @inputs, splice(@inputs, $i, 1);
}

#------------------------------------------------------------------ load trees
my @trees;
for my $in (@inputs) {
    my ($f, $from_dir) = @$in;
    my $t;
    if ($from_dir && !$opt{strict}) {
        my $why = not_a_tree($f);
        if (!$why) { $t = eval { load_tree($f) }; $why = $@ || 'could not be read' unless $t; }
        if (!$t) {
            $why =~ s/\s+\z//; $why =~ s/\n.*//s;
            print STDERR "WARNING: skipping '$f' (not usable as a tree: $why)\n";
            next;
        }
    } else {
        die "ERROR: '$f' is not a tree file: " . not_a_tree($f) . "\n" if !$from_dir && not_a_tree($f);
        $t = load_tree($f);
    }
    $t->{file} = $f;
    push @trees, $t;
}
die "ERROR: at least 2 usable tree files are needed; found " . scalar(@trees) . ".\n" if @trees < 2;

my %col_used;
for my $i (0 .. $#trees) {
    $trees[$i]{tag} = $i == 0 ? 'primary' : 'tree' . ($i + 1);
    (my $c = basename($trees[$i]{file})) =~ s/[\t\r\n]/_/g;
    $c .= "_" . ($i + 1) if $col_used{$c}++;                  # two files with the same name
    $trees[$i]{col} = $c;
}
note("\nTrees used (the numbers in every label follow this order, separated by '$opt{sep}'):\n");
note(sprintf("  %2d. %-8s %s\n", $_ + 1, $trees[$_]{tag}, $trees[$_]{file})) for 0 .. $#trees;
note("\n");

#------------------------------------------------------------- shared taxa
my %count;
$count{$_}++ for map { keys %{ $_->{leafkeys} } } @trees;
my @common = sort grep { $count{$_} == @trees } keys %count;
my $N = @common;
die "ERROR: only $N taxa are shared by all trees; at least 4 are needed to compare clades.\n" if $N < 4;
for my $t (@trees) {
    my $extra = keys(%{ $t->{leafkeys} }) - $N;
    printf STDERR "WARNING: %s (%s) has %d taxa not present in every tree; clades are compared on the %d shared taxa.\n",
        $t->{tag}, $t->{file}, $extra, $N if $extra;
}
my %idx;
@idx{@common} = (0 .. $#common);
my $nbytes = int(($N + 7) / 8);
my $ZERO = "\0" x $nbytes;
my $FULL = $ZERO;
vec($FULL, $_, 1) = 1 for 0 .. $N - 1;

#------------------------------------- supports, scaling and splits per tree
for my $t (@trees) {
    my @pre = preorder($t->{root});
    $t->{pre} = \@pre;

    # raw support values on internal, non-root nodes
    my @vals;
    for my $n (@pre) {
        next if !@{ $n->{children} } || $n == $t->{root};
        $n->{raw} = node_support($n, $t);
        push @vals, $n->{raw} if defined $n->{raw};
    }
    my $factor = 1;
    if (@vals) {
        my ($max) = sort { $b <=> $a } @vals;
        if ($opt{scale} eq 'auto' && $max <= 1) {
            $factor = 100;
            print STDERR "NOTE: $t->{tag} ($t->{file}): supports are on a 0-1 scale; multiplied by 100.\n";
        }
        print STDERR "WARNING: $t->{tag} ($t->{file}): support values above 100 found (max $max). Check the input.\n"
            if $max * $factor > 100;
    } else {
        print STDERR "WARNING: $t->{tag} ($t->{file}): no support values found in this tree.\n";
    }
    for my $n (@pre) {
        $n->{sup} = defined $n->{raw} ? int($n->{raw} * $factor + 0.5) : undef;   # round, don't truncate
    }
    print STDERR "NOTE: $t->{tag}: $t->{nonnum} internal label(s) were not numeric and were ignored.\n"
        if $t->{nonnum};

    # bipartitions, post-order
    for my $n (reverse @pre) {
        my $b = $ZERO;
        if (!@{ $n->{children} }) {
            vec($b, $idx{ $n->{key} }, 1) = 1 if exists $idx{ $n->{key} };
        } else {
            $b |= $_->{bits} for @{ $n->{children} };
        }
        $n->{bits} = $b;
    }
    my %splits;
    for my $n (@pre) {
        next if !@{ $n->{children} } || $n == $t->{root};
        my $key = split_key($n->{bits});
        next unless defined $key;
        $n->{split} = $key;
        # two nodes can give the same split (e.g. both children of a binary root)
        if (!exists $splits{$key} || (defined $n->{sup} && (!defined $splits{$key} || $n->{sup} > $splits{$key}))) {
            $splits{$key} = $n->{sup};
        }
    }
    $t->{splits} = \%splits;
}

#------------------------------------------------ combine onto primary tree
my $P = $trees[0];
my @others = @trees[1 .. $#trees];
my (@rows, %found, $n_internal);
my $id = 0;
for my $n (@{ $P->{pre} }) {
    next if !@{ $n->{children} } || $n == $P->{root};
    $n_internal++;
    my @sup    = ($n->{sup});
    my @status = (defined $n->{sup} ? 'present' : 'present_no_value');   # position 0 = primary tree
    for my $t (@others) {
        if (!defined $n->{split}) {
            push @sup, undef; push @status, 'not_comparable';
        } elsif (!exists $t->{splits}{ $n->{split} }) {
            push @sup, undef; push @status, 'absent';
        } elsif (!defined $t->{splits}{ $n->{split} }) {
            push @sup, undef; push @status, 'present_no_value'; $found{ $t->{tag} }++;
        } else {
            push @sup, $t->{splits}{ $n->{split} }; push @status, 'present'; $found{ $t->{tag} }++;
        }
    }
    $n->{id}     = ++$id;
    $n->{values} = \@sup;
    $n->{status} = [ @status[1 .. $#status] ];            # (the table lists the other trees only)
    $n->{label_out} = make_label(\@sup, \@status);
    push @rows, $n;
}

#------------------------------------------------------------------ outputs
my $nwk = to_newick($P->{root}, 0) . ";\n";
write_file("$prefix.tree", $nwk);

my @tags = map { $_->{tag} } @trees;
my $nex = "#NEXUS\n[ Created by tree_merger_multi.pl\n";
$nex .= sprintf "  %-8s = %s\n", $_->{tag}, $_->{file} for @trees;
$nex .= "  combined label = " . join($opt{sep}, @tags) . "\n]\n\n";
my @leafnames = map { $_->{label} } grep { !@{ $_->{children} } } @{ $P->{pre} };
$nex .= "BEGIN TAXA;\n  DIMENSIONS NTAX=" . scalar(@leafnames) . ";\n  TAXLABELS\n";
$nex .= "    " . quote_label($_) . "\n" for @leafnames;
$nex .= "  ;\nEND;\n\nBEGIN TREES;\n  TREE merged = " . ($P->{rooted} ? '[&R] ' : '[&U] ')
      . to_newick($P->{root}, 1) . ";\nEND;\n";
write_file("$prefix.nex", $nex);

my $tsv = join("\t", 'node_id', 'n_taxa', (map { "support_$_->{col}" } @trees),
               (map { "status_$_->{col}" } @trees[1 .. $#trees]), 'label', 'taxa') . "\n";
for my $n (@rows) {
    my @st = @{ $n->{status} };
    my @taxa = clade_taxa($n);
    $tsv .= join("\t", $n->{id}, scalar(@taxa),
                 (map { defined $_ ? $_ : 'NA' } @{ $n->{values} }),
                 @st, $n->{label_out}, join(',', @taxa)) . "\n";
}
write_file("$prefix.tsv", $tsv);

note("\nPrimary tree: $n_internal internal branches labelled.\n");
for my $t (@others) {
    note(sprintf("  found in %-6s (%s): %d of %d\n", $t->{tag}, $t->{file}, $found{ $t->{tag} } || 0, $n_internal));
}
print STDERR "Written: $prefix.tree  $prefix.nex  $prefix.tsv\n";
print STDERR "Folder:  " . (getcwd() // '?') . "\n";
logmsg("finished OK\n");
exit 0;

#==============================================================================
#  subroutines
#==============================================================================
sub usage {
    my ($code) = @_;
    open my $fh, '<', $0 or die;
    while (<$fh>) { next if $. == 1; last if /^use strict/; next unless s/^# ?//; print STDERR $_ unless /^=+$/ }
    exit $code;
}

# Is this file worth trying as a tree?  Returns '' if yes, else the reason why not.
sub not_a_tree {
    my ($f) = @_;
    open my $fh, '<:raw', $f or return "cannot be read ($!)";
    my $n = read($fh, my $buf, 4096);
    close $fh;
    return 'the file is empty' unless $n;
    return 'binary file' if $buf =~ /\0/;
    $buf =~ s/^\xEF\xBB\xBF//; $buf =~ s/^\s+//;
    return 'it does not start like a Newick or NEXUS tree' unless $buf =~ /^(?:\(|\[|#nexus)/i;
    return '';
}

# Shell-style pattern (* and ?) -> regular expression.
sub glob2re {
    my ($g) = @_;
    my $re = join '', map { $_ eq '*' ? '.*' : $_ eq '?' ? '.' : quotemeta($_) } split //, $g;
    return qr/^$re$/s;
}

# "Natural" sort: tree2 before tree10.
sub natcmp {
    my ($x, $y) = @_;
    my @a = lc($x) =~ /(\d+|\D+)/g;
    my @b = lc($y) =~ /(\d+|\D+)/g;
    while (@a && @b) {
        my ($p, $q) = (shift @a, shift @b);
        my $r = ($p =~ /^\d/ && $q =~ /^\d/) ? ($p <=> $q) : ($p cmp $q);
        return $r if $r;
    }
    return (@a <=> @b) || ($x cmp $y);
}

sub write_file {
    my ($f, $txt) = @_;
    open my $fh, '>', $f
        or die "Cannot write '$f' in folder '" . (getcwd() // '?') . "': $!\n";
    print $fh $txt;
    close $fh or die "Cannot finish writing '$f': $!\n";
    logmsg("wrote: " . (abs_path($f) // $f) . "\n");
}

# Label for one node. $v = support values (primary first, undef = none),
# $s = status of each tree: present | present_no_value | absent | not_comparable.
sub make_label {
    my ($v, $s) = @_;
    if ($opt{format} eq 'digits') {
        return join '', map { defined $_ ? sprintf('%03d', $_ > 999 ? 999 : $_ < 0 ? 0 : $_) : '000' } @$v;
    }
    my $sep = $opt{spaces} ? " $opt{sep} " : $opt{sep};
    return join $sep, map {
        defined $v->[$_] ? ($opt{pad} ? sprintf('%0*d', $opt{pad}, $v->[$_]) : $v->[$_])
                         : ($s->[$_] eq 'present_no_value' ? $opt{novalue} : $opt{absent})
    } 0 .. $#$v;
}

# Normalised, unrooted key for a split; undef if trivial (fewer than 2 taxa on a side).
sub split_key {
    my ($b) = @_;
    my $c = unpack('%32b*', $b);
    return undef if $c < 2 || $c > $N - 2;
    $b = $b ^ $FULL if vec($b, 0, 1);      # always take the side without taxon 0
    return $b;
}

sub preorder {
    my ($root) = @_;
    my (@out, @stack);
    @stack = ($root);
    while (@stack) {
        my $n = pop @stack;
        push @out, $n;
        push @stack, reverse @{ $n->{children} };
    }
    return @out;
}

sub clade_taxa {
    my ($n) = @_;
    return map { $_->{label} } grep { !@{ $_->{children} } } preorder($n);
}

# Support value of an internal node: from its label, else from a comment.
sub node_support {
    my ($n, $t) = @_;
    my $l = $n->{label};
    if (defined $l && length $l) {
        if ($l =~ /^\s*$NUM(?:\s*[\/|]\s*$NUM)*\s*$/) {
            my @nums = $l =~ /($NUM)/g;
            my $v = $opt{pick} eq 'first' ? $nums[0]
                  : $opt{pick} eq 'last'  ? $nums[-1]
                  :                         $nums[ $opt{pick} - 1 ];
            if (@nums > 1 && !$t->{warned_multi}++) {
                print STDERR "NOTE: $t->{tag}: labels hold several values (e.g. '$l'); using --pick $opt{pick}.\n";
            }
            return $v if defined $v;
        } else {
            $t->{nonnum}++;
        }
    }
    for my $c (@{ $n->{comments} }) {
        return $1 if $c =~ /^\s*($NUM)\s*$/;                                   # :0.1[98]
        return $1 if $c =~ /(?:^|[&,\s])(?:prob|posterior|support|bootstrap|bs|pp)\s*=\s*"?($NUM)/i;  # [&prob=1.0]
    }
    return undef;
}

#--------------------------------------------------------------- file input
sub load_tree {
    my ($file) = @_;
    open my $fh, '<', $file or die "Cannot open '$file': $!\n";
    my $txt = do { local $/; <$fh> };
    close $fh;
    die "File '$file' is empty\n" unless defined $txt && $txt =~ /\S/;
    $txt =~ s/^\xEF\xBB\xBF//;
    $txt =~ s/\r\n?/\n/g;

    my (%tr, $start, $rooted);
    if ($txt =~ /\A\s*#NEXUS/i) {
        if ($txt =~ /\btranslate\s+(.*?);/is) {
            my $block = $1;
            while ($block =~ /\s*([^\s,]+)\s+('(?:[^']|'')*'|[^\s,]+)\s*,?/g) {
                my ($k, $v) = ($1, $2);
                if ($v =~ s/^'(.*)'$/$1/s) { $v =~ s/''/'/g }
                $tr{$k} = $v;
            }
        }
        my $ntrees = () = $txt =~ /^\s*u?tree\s+/gmi;
        die "No TREE statement found in NEXUS file '$file'\n" unless $ntrees;
        print STDERR "WARNING: '$file' contains $ntrees trees; using the first.\n" if $ntrees > 1;
        $txt =~ /^\s*u?tree\s+\*?\s*(?:'(?:[^']|'')*'|[^\s=]+)\s*=\s*/gmi;
        $start = pos($txt);
    } else {
        $start = 0;
    }
    my ($root, $rest) = parse_newick(substr($txt, $start), $file);
    if ($txt !~ /\A\s*#NEXUS/i && $rest =~ /\(/) {
        print STDERR "WARNING: '$file' contains more than one tree; using the first.\n";
    }

    my (%leafkeys, @leaves);
    for my $n (preorder($root)) {
        next if @{ $n->{children} };
        die "ERROR: '$file' has a leaf without a name\n" unless defined $n->{label};
        $n->{label} = $tr{ $n->{label} } if exists $tr{ $n->{label} };
        (my $key = $n->{label}) =~ s/\s+/_/g;     # 'Homo sapiens' == Homo_sapiens
        die "ERROR: taxon '$n->{label}' occurs twice in '$file'\n" if $leafkeys{$key}++;
        $n->{key} = $key;
    }
    die "ERROR: '$file' does not contain a usable tree (only " . scalar(keys %leafkeys) . " taxon name(s) found)\n"
        if keys(%leafkeys) < 3;
    $rooted = @{ $root->{children} } == 2 ? 1 : 0;
    $rooted = 1 if grep { /^&R$/i } @{ $root->{comments} };
    $rooted = 0 if grep { /^&U$/i } @{ $root->{comments} };
    return { root => $root, leafkeys => \%leafkeys, rooted => $rooted };
}

#------------------------------------------------------------ Newick parser
# A real recursive-descent parser: handles quoted labels, comments [..],
# missing branch lengths, polytomies, whitespace and newlines anywhere.
my ($S, $POS, $LEN, $FILE);

sub parse_newick {
    my ($str, $file) = @_;
    ($S, $POS, $LEN, $FILE) = ($str, 0, length $str, $file);
    my @pre = skip_ws_comments();
    perr('no tree found') if $POS >= $LEN;
    my $root = parse_node();
    unshift @{ $root->{comments} }, @pre;
    if ($POS < $LEN && substr($S, $POS, 1) eq ';') { $POS++ }
    else { print STDERR "WARNING: '$file': tree does not end with ';' (accepted anyway).\n" }
    return ($root, substr($S, $POS));
}

sub perr {
    my ($msg) = @_;
    my $from = $POS > 30 ? $POS - 30 : 0;
    my $ctx = substr($S, $from, 60);
    $ctx =~ s/\s+/ /g;
    die "ERROR parsing '$FILE' at character $POS: $msg\n   near: ...$ctx...\n";
}

sub skip_ws_comments {
    my @c;
    while ($POS < $LEN) {
        my $ch = substr($S, $POS, 1);
        if ($ch =~ /\s/) { $POS++; next }
        if ($ch eq '[') { push @c, read_comment(); next }
        last;
    }
    return @c;
}

sub read_comment {
    my ($depth, $start) = (0, $POS);
    while ($POS < $LEN) {
        my $ch = substr($S, $POS++, 1);
        $depth++ if $ch eq '[';
        $depth-- if $ch eq ']';
        return substr($S, $start + 1, $POS - $start - 2) if $depth == 0;
    }
    perr('unterminated [comment]');
}

sub parse_node {
    my $node = { children => [], comments => [] };
    push @{ $node->{comments} }, skip_ws_comments();
    if ($POS < $LEN && substr($S, $POS, 1) eq '(') {
        $POS++;
        while (1) {
            push @{ $node->{children} }, parse_node();
            push @{ $node->{comments} }, skip_ws_comments();
            perr('unexpected end of tree (unbalanced parentheses?)') if $POS >= $LEN;
            my $ch = substr($S, $POS, 1);
            if    ($ch eq ',') { $POS++; next }
            elsif ($ch eq ')') { $POS++; last }
            else               { perr("expected ',' or ')' but found '$ch'") }
        }
    }
    push @{ $node->{comments} }, skip_ws_comments();
    my ($label, $quoted) = read_label();
    $node->{label}  = $label;
    $node->{quoted} = $quoted;
    push @{ $node->{comments} }, skip_ws_comments();
    if ($POS < $LEN && substr($S, $POS, 1) eq ':') {
        $POS++;
        push @{ $node->{comments} }, skip_ws_comments();
        pos($S) = $POS;
        if ($S =~ /\G($NUM)/gc) { $node->{length} = $1; $POS = pos($S) }
        else                    { perr('branch length after ":" is not a number') }
        push @{ $node->{comments} }, skip_ws_comments();
    }
    return $node;
}

sub read_label {
    return (undef, 0) if $POS >= $LEN;
    my $ch = substr($S, $POS, 1);
    if ($ch eq "'" || $ch eq '"') {
        my ($q, $out) = ($ch, '');
        $POS++;
        while (1) {
            perr('unterminated quoted label') if $POS >= $LEN;
            my $c = substr($S, $POS++, 1);
            if ($c eq $q) {
                if ($POS < $LEN && substr($S, $POS, 1) eq $q) { $out .= $q; $POS++; next }
                last;
            }
            $out .= $c;
        }
        return ($out, 1);
    }
    pos($S) = $POS;
    if ($S =~ /\G([^()\[\]',:;]+)/gc) {
        $POS = pos($S);
        (my $l = $1) =~ s/^\s+|\s+$//g;
        return (length $l ? $l : undef, 0);
    }
    return (undef, 0);
}

#------------------------------------------------------------ Newick writer
sub quote_label {
    my ($l) = @_;
    return '' unless defined $l && length $l;
    return $l unless $l =~ /[\s()\[\]',:;"]/;
    (my $x = $l) =~ s/'/''/g;
    return "'$x'";
}

sub to_newick {
    my ($root, $annotate) = @_;
    # iterative writer (safe for very deep trees)
    my $out = '';
    my @stack = ([$root, 0]);
    while (@stack) {
        my $fr = $stack[-1];
        my ($n, $i) = @$fr;
        my $kids = $n->{children};
        if (@$kids && $i < @$kids) {
            $out .= $i == 0 ? '(' : ',';
            $fr->[1]++;
            push @stack, [ $kids->[$i], 0 ];
            next;
        }
        pop @stack;
        if (@$kids) {
            $out .= ')';
            $out .= quote_label($n->{label_out}) if defined $n->{label_out};
            if ($annotate && defined $n->{id}) {
                my @a = ("id=$n->{id}");
                push @a, 'combined="' . $n->{label_out} . '"';
                for my $k (0 .. $#{ $n->{values} }) {
                    push @a, "$trees[$k]{tag}=$n->{values}[$k]" if defined $n->{values}[$k];
                }
                $out .= '[&' . join(',', @a) . ']';
            }
        } else {
            $out .= quote_label($n->{label});
        }
        $out .= ':' . $n->{length} if defined $n->{length};
    }
    return $out;
}
