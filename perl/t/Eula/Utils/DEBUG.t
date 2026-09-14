use strict;
use warnings;
use Test::More;
use FindBin qw($Bin);
use lib "$Bin/../../../lib";
use Eula::Utils::DEBUG;

# Helpers ############################
sub dies_like {
    my ($code, $expected, $desc) = @_;

    eval { $code->() };
    like($@, $expected, $desc);
}

sub capture {
    my ($code) = @_;

    my $output = '';
    open(my $fh, '>', \$output) or die "Cannot capture STDOUT: $!\n";
    my $old_fh = select($fh);

    eval { $code->() };
    my $error = $@;

    select($old_fh);
    close($fh);

    die $error if ($error);

    return $output;
}

# Test ftime
subtest 'ftime' => sub {
    my @cases = (
        [0, qr/^\d{4}\-\d{2}\-\d{2}\-\d{2}\-\d{2}\-\d{2}$/, 'ftime(0) returns correct format'],
        [1, qr/^\d{4}\-\d{2}\-\d{2} \d{2}:\d{2}:\d{2}$/, 'ftime(1) returns correct format with space'],
        [undef, qr/^\d{4}\-\d{2}\-\d{2}\-\d{2}\-\d{2}\-\d{2}$/, 'ftime() returns correct format'],
    );

    foreach my $case (@cases) {
        my ($no_space, $expected, $desc) = @{$case};
        like(ftime($no_space), $expected, $desc);
    }
};

# Test check_ref
subtest 'check_ref' => sub {
    my @cases = (
        [{},       'HASH',  undef,       1, 'check_ref with HASH ref returns true'],
        [[],       'ARRAY', undef,       1, 'check_ref with ARRAY ref returns true'],
        [{},       'ARRAY', {stop => 0}, 0, 'check_ref with wrong ref type returns false'],
        ['scalar', 'HASH',  {stop => 0}, 0, 'check_ref with non-ref returns false'],
        [{},       'HASH',  {stop => 0}, 1, 'check_ref with stop => 0 and correct type'],
        [[],       'HASH',  {stop => 0}, 0, 'check_ref with stop => 0 and wrong type'],
    );

    foreach my $case (@cases) {
        my ($var, $type, $opts, $expected, $desc) = @{$case};
        is(check_ref($var, $type, $opts), $expected, $desc);
    }

    dies_like(
        sub { check_ref({}, 'ARRAY') },
        qr/Expected a reference of type 'ARRAY'/,
        'check_ref dies by default for wrong ref type (stop enabled)'
    );

    dies_like(
        sub { check_ref('scalar', 'HASH', {stop => 1}) },
        qr/Expected a reference of type 'HASH'/,
        'check_ref dies for non-reference value when stop enabled'
    );
};

# Test deref
subtest 'deref' => sub {
    my $scalar = 'test';
    is(deref($scalar), $scalar, 'deref scalar returns value');

    my $scalar_ref = \$scalar;
    is(deref($scalar_ref), $scalar, 'deref SCALAR ref returns value');

    my $array = [1, 2, 3];
    my @array_result = deref($array);
    is_deeply(\@array_result, $array, 'deref ARRAY ref returns array');

    my $hash = {a => 1, b => 2};
    my %hash_result = deref($hash);
    is_deeply(\%hash_result, {a => 1, b => 2}, 'deref HASH ref returns hash');

    my $ref_ref = \$scalar_ref;
    is(deref($ref_ref), 'test', 'deref REF ref returns value');

    my $code = sub { return 'code'; };
    is(deref($code), 'code', 'deref CODE ref calls and returns result');

    my $glob = \*STDOUT;
    ok(deref($glob), 'deref GLOB ref returns glob');

    my $undef;
    is(deref($undef), undef, 'deref undef returns undef');
};

# Test get_omits
subtest 'get_omits' => sub {
    my @cases = (
        ['1,3-5,7',    [[1,2], [3,5], [7,8]],  'get_omits parses comma-separated values'],
        ['',           [],                     'get_omits with empty string returns empty array'],
        [undef,        [],                     'get_omits with undef returns empty array'],
        ['10-15',      [[10,15]],              'get_omits parses single range'],
        ['2,5:7,9-12', [[2,3], [5,7], [9,12]], 'get_omits parses complex string'],
    );

    foreach my $case (@cases) {
        my ($omits, $expected, $desc) = @{$case};
        is_deeply(get_omits($omits), $expected, $desc);
    }
};

# Test omit_array
subtest 'omit_array' => sub {
    my @cases = (
        [[1, 2, 3, 4, 5], [1, 3], [1, 3, 5], 'omit_array removes elements at specified indices'],
        [[1, 2, 3],       [],      [1, 2, 3], 'omit_array with empty omits does nothing'],
        [[1, 2, 3],       undef,   [1, 2, 3], 'omit_array with undef omits does nothing'],
    );

    foreach my $case (@cases) {
        my ($array, $omits, $expected, $desc) = @{$case};
        omit_array($array, $omits);
        is_deeply($array, $expected, $desc);
    }
};

# Test omit_array_by_ranges
subtest 'omit_array_by_ranges' => sub {
    my @cases = (
        [[1, 2, 3, 4, 5, 6, 7], [[1, 3], [5, 7]], [1, 4, 5], 'omit_array_by_ranges removes elements in ranges'],
        [[1, 2, 3],             [],                [1, 2, 3], 'omit_array_by_ranges with empty omits does nothing'],
        [[1, 2, 3],             undef,             [1, 2, 3], 'omit_array_by_ranges with undef omits does nothing'],
    );

    foreach my $case (@cases) {
        my ($array, $omits, $expected, $desc) = @{$case};
        omit_array_by_ranges($array, $omits);
        is_deeply($array, $expected, $desc);
    }
};

# Test require_opt
subtest 'require_opt' => sub {
    my $opts = {key1 => 'value1', key2 => 'value2'};
    is(
        require_opt($opts, 'key1'),
        'value1',
        'require_opt returns value for existing key'
    );

    dies_like(sub { require_opt($opts, 'nonexistent') }, qr/is required in function/, 'require_opt dies for missing key');

    dies_like(
        sub { require_opt('not_hash', 'key') },
        qr/Expected a reference of type 'HASH'/,
        'require_opt dies for non-hashref'
    );
};

# Test require_defined_opt
subtest 'require_defined_opt' => sub {
    my $opts = {key1 => 'value1', key2 => undef, key3 => 0};
    is(
        require_defined_opt($opts, 'key1'),
        'value1',
        'require_defined_opt returns value for defined key'
    );

    is(
        require_defined_opt($opts, 'key3'),
        0,
        'require_defined_opt returns 0 (defined but false)'
    );

    dies_like(
        sub { require_defined_opt($opts, 'key2') },
        qr/is required to be defined in function/,
        'require_defined_opt dies for key with undef value'
    );

    dies_like(
        sub { require_defined_opt('not_hash', 'key') },
        qr/Expected a reference of type 'HASH'/,
        'require_defined_opt dies for non-hashref'
    );
};

# Test check_keys_required
subtest 'check_keys_required' => sub {
    my $opts = {key1 => 'val1', key2 => 'val2', key3 => ''};

    eval { check_keys_required($opts, 'key1', 'key2'); };
    is($@, '', 'check_keys_required passes when all keys are present and non-empty');

    dies_like(
        sub { check_keys_required($opts, 'key1', 'key3') },
        qr/Required key 'key3' not found/,
        'check_keys_required dies for key with empty string value'
    );

    dies_like(
        sub { check_keys_required($opts, 'nonexistent') },
        qr/Required key 'nonexistent' not found/,
        'check_keys_required dies for missing key'
    );
};

# Test stop
subtest 'stop' => sub {
    dies_like(sub { stop('test error') }, qr/ERROR: test error/, 'stop throws exception with message');
};

# Test warning
subtest 'warning' => sub {
    my $warning;
    local $SIG{__WARN__} = sub { $warning = shift; };
    warning('test warning');
    like($warning, qr/WARN: test warning/, 'warning outputs warning message');
};

# Test excu_shell
subtest 'excu_shell' => sub {
    my $output = capture(sub { excu_shell('echo "hello"', {run => 0}) });
    like($output, qr/echo "hello"/, 'excu_shell prints command when run=0');

    $output = capture(sub { excu_shell('echo "hello"', {run => 1, print => 0}) });
    is($output, '', 'excu_shell does not print when print=0');

    $output = capture(sub { excu_shell('echo "hello"', {run => 1, print => 1}) });
    like($output, qr/echo "hello"/, 'excu_shell prints command when print=1');

    my $result = excu_shell('echo "test"');
    is($result, undef, 'excu_shell returns undef on success');

    dies_like(sub { excu_shell('false') }, qr/Error when runing shell command/, 'excu_shell throws on failure');
};

# Test time_log
subtest 'time_log' => sub {
    like(
        capture(sub { time_log('test message') }),
        qr/\[\d{4}\-\d{2}\-\d{2}\-\d{2}\-\d{2}\-\d{2}\] test message/,
        'time_log outputs formatted message'
    );
};

# Test message
subtest 'message' => sub {
    my @cases = (
        ['Info',    'test info',    'message outputs info message'],
        ['Error',   'test error',   'message outputs error message'],
        ['Warning', 'test warning', 'message outputs warning message'],
    );

    foreach my $case (@cases) {
        my ($word, $text, $desc) = @{$case};
        my $output = capture(sub { message($word, $text) });
        like($output, qr/\[.*\]\[.*\Q$word\E.*\] \Q$text\E/, $desc);
    }
};

# In-file test classes; keeps these tests independent of other project modules
{
    package TestClass;

    sub new {
        my ($class) = @_;
        return bless {}, $class;
    }

    package TestClass::Other;

    sub new {
        my ($class) = @_;
        return bless {}, $class;
    }
}

# Test is_instance_of
subtest 'is_instance_of' => sub {
    my $object = TestClass->new();
    ok(is_instance_of($object, 'TestClass'), 'is_instance_of returns true for correct class');
    ok(!is_instance_of($object, 'TestClass::Other'), 'is_instance_of returns false for wrong class');

    my $non_object = { key => 'value' };
    ok(!is_instance_of($non_object, 'TestClass'), 'is_instance_of returns false for hashref');

    ok(!is_instance_of(undef, 'TestClass'), 'is_instance_of returns false for undef');
};

# Test is_nonempty_string
subtest 'is_nonempty_string' => sub {
    my @cases = (
        ['hello', 1, 'returns true for non-empty string'],
        ['0',     1, 'returns true for string "0" (non-empty though falsy)'],
        [' ',     1, 'returns true for whitespace string'],
        ['',      0, 'returns false for empty string'],
        [undef,   0, 'returns false for undef'],
        [{},      0, 'returns false for hashref'],
        [[],      0, 'returns false for arrayref'],
        [sub {},  0, 'returns false for coderef'],
    );

    foreach my $case (@cases) {
        my ($value, $expected, $desc) = @{$case};
        is(is_nonempty_string($value), $expected, "is_nonempty_string $desc");
    }
};

# Test require_class
subtest 'require_class' => sub {
    my $object = TestClass->new();
    my $result = require_class($object, 'TestClass');
    is($result, undef, 'require_class returns undef for correct class');

    dies_like(
        sub { require_class($object, 'TestClass::Other') },
        qr/Expected a reference of class/,
        'require_class dies for wrong class'
    );

    dies_like(
        sub { require_class({ key => 'value' }, 'TestClass') },
        qr/Expected a reference of class/,
        'require_class dies for non-object'
    );
};

done_testing();
