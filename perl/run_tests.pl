#!/usr/bin/env perl

# One-click runner for all unit tests (*.t) under perl/t/.
# Core-only implementation: no TAP::Harness / prove required.
# Usage: perl run_tests.pl [-v|-q] [target_dir_or_file ...]

use strict;
use warnings;

my $USAGE =<<USAGE;
Usage:

  perl $0 [options] [target ...]

  Run the unit tests by invoking an interpreter on every *.t file under the
  given targets (collected recursively). Default target: t/ (all unit tests).
  No prove / TAP::Harness needed: core Perl only.

  options:
	-v, --verbose   Stream the full TAP output of every test.
	-q, --quiet     Do not show per-test output, only the summary.
	-h, --help      Show this message.

  examples:
	perl $0                          # run all unit tests under perl/t/
	perl $0 t/Eula t/EulaReport      # run tests of two subdirectories
	perl $0 t/Eula/Utils/DEBUG.t     # run one test file
	perl $0 -v                       # run all tests, verbose output

USAGE

use FindBin qw($Bin);   # core module; the tests themselves use it as well

my $VERBOSE = 0;
my $QUIET   = 0;
my $HELP    = 0;
my @targets;
my $no_more_opts = 0;

foreach my $arg (@ARGV) {
	if ($no_more_opts) {
		push @targets, $arg;
		next;
	}
	if ($arg eq '--')                        { $no_more_opts = 1; next; }
	if ($arg eq '-v' || $arg eq '--verbose') { $VERBOSE     = 1; next; }
	if ($arg eq '-q' || $arg eq '--quiet')   { $QUIET       = 1; next; }
	if ($arg eq '-h' || $arg eq '--help')    { $HELP        = 1; next; }
	die "Unknown option: `$arg`\n$USAGE" if ($arg =~ /^-/);
	push @targets, $arg;
}

if ($HELP) {
	print $USAGE;
	exit(0);
}

# Always work from the directory of this script (perl/), so that lib/ and
# t/ resolve consistently no matter where the script is invoked.
chdir($Bin) or die "Cannot chdir to `$Bin`: $!\n";

@targets = ("t") unless (@targets);
my @tests = &collect_tests(@targets);

die "No test file (*.t) found in: @targets\n" unless (@tests);

my @inc_opts = map { "-I$_" } grep { -d } ("lib", "t/lib");

my $width = 0;
foreach my $test (@tests) {
	$width = length($test) if (length($test) > $width);
}

my $passed = 0;
my @failed;

foreach my $test (@tests) {
	my ($why, $output) = &run_test($test, @inc_opts);

	if (!$why) {
		$passed++;
		printf("%-${width}s .. ok\n", $test) unless ($QUIET);
		next;
	}

	push @failed, $test;
	printf("%-${width}s .. FAILED (%s)\n", $test, $why) unless ($QUIET);
	print @{$output}, "\n" unless ($VERBOSE || $QUIET);
}

# Summary #################################
print "\n" unless ($QUIET);
if (@failed) {
	print "Failed tests:\n";
	print "\t$_\n" foreach (@failed);
} else {
	print "All tests successful.\n";
}
printf("Files=%d, Passed=%d, Failed=%d\n",
	scalar(@tests), $passed, scalar(@failed));
printf("Result: %s\n", @failed ? "FAIL" : "PASS");

exit(@failed ? 1 : 0);

# Sub-routines ############################
sub collect_tests {
	my @roots = @_;
	my @files;

	foreach my $root (@roots) {
		die "No such file or directory: `$root`\n" unless (-e $root);
		if (-d $root) {
			push @files, @{&find_tests($root)};
			next;
		}
		push @files, $root;
	}

	return sort @files;
}

sub find_tests {
	my ($dir) = @_;
	my @files;

	opendir(my $dh, $dir) or die "Cannot open directory `$dir`: $!\n";
	foreach my $entry (readdir($dh)) {
		next if ($entry eq '.' || $entry eq '..');
		my $path = "$dir/$entry";
		if (-d $path) {
			push @files, @{&find_tests($path)};
		} elsif (-f $path && $path =~ /\.t$/) {
			push @files, $path;
		}
	}
	closedir($dh);

	return \@files;
}

sub run_test {
	my ($test, @inc_opts) = @_;

	open(my $fh, '-|', $^X, @inc_opts, $test)
		or die "Cannot run test `$test` with `$^X`: $!\n";

	my @output;
	while (my $line = <$fh>) {
		push @output, $line;
		print $line if ($VERBOSE);
	}
	close($fh);

	my $status = $?;
	my $why = "";
	$why = "signal " . ($status & 127) if ($status & 127);
	$why = "exit " . ($status >> 8)    if (!$why && ($status >> 8));
	$why = "status $status"            if (!$why && $status);
	if (!$why) {
		my $bad = grep { /^not ok\b/ && !/#\s*TODO\b/i } @output;
		$why = "$bad test(s) marked 'not ok' in TAP output" if ($bad);
	}

	return ($why, \@output);
}
