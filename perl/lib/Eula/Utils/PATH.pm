package Eula::Utils::PATH;

use strict;
use warnings;

use Cwd qw/abs_path/;
use File::Basename qw/dirname/;

use Eula::Utils::DEBUG qw/stop/;

use lib dirname(__FILE__)."/../../vendor/lib/perl5";
use File::Copy::Recursive qw/rcopy/;
use File::Remove qw/rm/;

require Exporter;
our @ISA = qw(Exporter);
our @EXPORT = qw(cp_paths empty_dir find_paths real_path rm_paths);

sub real_path {
	my ($path, $opts) = @_;

	$opts //= {};
	$opts->{must_work} //= 0;

	my $norm_path = abs_path($path);
	if (defined $norm_path) {
		$norm_path = undef unless (-e $norm_path);
	}
	return $norm_path if defined $norm_path;

	$path =~ s/\/+$//g;
	return $path unless $opts->{must_work};

	stop('No such file or directory: ', $path);
}

sub rm_paths {
	rm(\1, $_) foreach (@_);
}

sub cp_paths {
	my ($src, $dst) = @_;
	rcopy($src, $dst);
}

sub empty_dir {
	my ($dir) = @_;
    opendir(my $dh, $dir) or die "Cannot open directory $dir: $!";

    while (my $entry = readdir($dh)) {
        next if ($entry eq '.' || $entry eq '..');
        closedir($dh);
        return 0;
    }
    closedir($dh);
    return 1;
}

sub find_paths {
	my ($dir, $pattern, $opts) = @_;

	$opts //= {};
	$opts->{recursive} //= 0;
	$opts->{files_only} //= 0;

	$dir = real_path($dir, {must_work => 1});

	my @results;
	_find_paths_recurse($dir, $pattern, $opts, \@results);

	@results = sort @results;
	return \@results;
}

sub _find_paths_recurse {
	my ($dir, $pattern, $opts, $results) = @_;

	opendir(my $dh, $dir) or stop("Cannot open directory $dir: $!");
	my @entries = readdir($dh);
	closedir($dh);

	foreach my $entry (sort @entries) {
		next if ($entry eq '.' || $entry eq '..');

		my $full_path = "$dir/$entry";

		if ($entry =~ /$pattern/) {
			if ($opts->{files_only}) {
				push @$results, $full_path if (-f $full_path);
			} else {
				push @$results, $full_path;
			}
		}

		if ($opts->{recursive} && -d $full_path) {
			_find_paths_recurse($full_path, $pattern, $opts, $results);
		}
	}
}

1;
