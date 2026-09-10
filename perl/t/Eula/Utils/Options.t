use strict;
use warnings;
use Test::More;
use FindBin qw($Bin);
use lib "$Bin/../../../lib";
use Eula::Utils::Options;
use File::Temp qw(tempdir);

# Test get_defaults
subtest 'get_defaults' => sub {
    my $opts = {};
    my $defaults = {key1 => 'value1', key2 => 'value2'};
    get_defaults($opts, $defaults);
    foreach (keys %$defaults) {
        is($opts->{$_}, $defaults->{$_}, "get_defaults sets missing key $_");
    }

    $opts = {key1 => 'existing'};
    get_defaults($opts, $defaults);
    is($opts->{key1}, 'existing', 'get_defaults preserves existing key');
    is($opts->{key2}, 'value2', 'get_defaults sets missing key2');

    $opts = {key1 => '', key2 => 'existing'};
    get_defaults($opts, $defaults);
    is($opts->{key1}, '', 'get_defaults preserves empty string');
    is($opts->{key2}, 'existing', 'get_defaults preserves non-empty value');
};

# Test get_defaults with undef defaults
subtest 'get_defaults with undef defaults' => sub {
    my $opts = {key1 => 'value1'};
    get_defaults($opts, undef);
    is($opts->{key1}, 'value1', 'get_defaults handles undef defaults');
};

# Test norm_option_array
subtest 'norm_option_array' => sub {
    my @lines = ('line1', 'line2', 'line3');
    my $tmp_dir = tempdir(CLEANUP => 1);
    my $tmp_file = "$tmp_dir/options.txt";
    open my $fh, '>', $tmp_file or die;
    print $fh join("\n", @lines) . "\n";
    close $fh;

    my @cases = (
        [undef, [], 'norm_option_array with undef returns empty array'],
        ['', [], 'norm_option_array with empty string'],
        ['single_value', ['single_value'], 'norm_option_array with scalar returns array'],
        ['a,b,c', ['a', 'b', 'c'], 'norm_option_array splits comma-separated string'],
        [['x', 'y', 'z'], ['x', 'y', 'z'], 'norm_option_array with array ref returns same array'],
        [['a,b', ['c', 'd,e']], ['a', 'b', 'c', 'd', 'e'], 'norm_option_array handles nested arrays recursively'],
        [$tmp_file, \@lines, 'norm_option_array reads options from file'],
        ['/non/existent/path.txt', ['/non/existent/path.txt'], 'norm_option_array treats non-existent file as scalar'],
    );

    foreach my $case (@cases) {
        my ($input, $expected, $desc) = @{$case};
        is_deeply(norm_option_array($input), $expected, $desc);
    }
};

# Test get_options_from_args
subtest 'get_options_from_args' => sub {
    my @cases = (
        [['-key1', 'value1', '-key2', 'value2'], {key1 => 'value1', key2 => 'value2', ARGV => []}, 'parses key-value pairs'],
        [['-flag', '-other', 'val'], {flag => 'TRUE', other => 'val', ARGV => []}, 'sets flag to TRUE then key-value'],
        [['arg1', 'arg2', '-opt', 'val'], {opt => 'val', ARGV => ['arg1', 'arg2']}, 'collects positional args'],
        [['input.txt', '-verbose'], {verbose => 'TRUE', ARGV => ['input.txt']}, 'flag after positional arg'],
    );

    foreach my $case (@cases) {
        my ($args, $expected, $desc) = @{$case};
        my %opts = get_options_from_args(@{$args});
        is_deeply(\%opts, $expected, $desc);
    }
};

done_testing();
