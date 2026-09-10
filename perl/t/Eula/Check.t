use strict;
use warnings;
use Test::More;
use FindBin qw($Bin);
use lib "$Bin/../../lib";
use Eula::Check;
use File::Temp qw(tempdir);

my $tmp_dir = tempdir(CLEANUP => 1);
my $data_dir = "$tmp_dir/data";
mkdir $data_dir;
mkdir "$data_dir/genes";

my $real_file = "$data_dir/sample.txt";
open my $fh, '>', $real_file or die $!;
print $fh "hello\n";
close $fh;

my $rel_file = "$data_dir/genes/mt_list.xls";
open my $fh2, '>', $rel_file or die $!;
print $fh2 "gene\tlist\n";
close $fh2;

my $conf = {
	project_id => 'GDR0000_std_1',
	species    => 'Mus_musculus',
	version    => '7.2',
	experiment_design => {
		ref => $data_dir,
		sample_order => [qw/a b/],
		samples => {
			a => {
				dirs => $data_dir,
				exp_file => $real_file,
				expected_cell => 1000,
				empty_list => [],
			},
			b => {
				dirs => [ $data_dir, "$tmp_dir/not_exist" ],
				expected_cell => 'abc',
			},
		},
	},
	Analysis => {
		cluster => { resolution => 0.5 },
		integration => { method => 'harmony' },
		RNAVelocity => 1,
		'is.doubletfinder' => 1,
	},
	mito_list => 'genes/mt_list.xls',  # relative path, resolved via base_dir
};

sub new_check {
	return Eula::Check->new({
		data     => $conf,
		base_dir => $data_dir,
		name     => 'test_conf',
	});
}

subtest 'require' => sub {
	my $check = new_check();

	ok($check->require('project_id'), 'required key present passes');
	ok($check->require(['experiment_design', 'ref']), 'nested required key passes');
	ok(!$check->require('no_such_key'), 'missing key fails');
	ok(!$check->require(['no_such', 'deep']), 'missing nested key fails');

	my $null_conf = Eula::Check->new({ data => { a => undef, b => '' } });
	ok(!$null_conf->require('a'), 'null value fails require');
	ok(!$null_conf->require('b'), 'empty string fails require');

	my $clean = new_check();
	ok($clean->is_ok(), 'no errors when all checks pass');
};

subtest 'require with can_be_null' => sub {
	my $conf = { a => undef, b => '', c => 'x' };
	my $check = Eula::Check->new({ data => $conf });

	ok($check->require('a', { can_be_null => 1 }), 'null value passes with can_be_null');
	ok($check->require('b', { can_be_null => 1 }), 'empty string passes with can_be_null');
	ok($check->require('c', { can_be_null => 1 }), 'normal value passes with can_be_null');
	ok(!$check->require('no_such', { can_be_null => 1 }), 'missing key still fails with can_be_null');

	# without the flag, default behavior is unchanged
	my $check2 = Eula::Check->new({ data => { a => undef } });
	ok(!$check2->require('a'), 'null value still fails without can_be_null');
};

subtest 'require_all' => sub {
	my $check = new_check();

	is($check->require_all(['project_id', 'species']), 0, 'all present -> 0 failures');
	is($check->require_all(['project_id', 'no_such']), 1, 'one missing -> 1 failure');
	is($check->require_all(['a', 'b', 'c']), 3, 'three missing -> 3 failures');

	# can_be_null propagates to all keys
	my $null_check = Eula::Check->new({ data => { a => undef, b => 'x' } });
	is($null_check->require_all(['a', 'b'], { can_be_null => 1 }), 0,
		'can_be_null propagates in require_all');
};

subtest 'print_errors' => sub {
	my $check = new_check();
	$check->require('no_such_key');
	$check->enum(['Analysis', 'integration', 'method'], [qw/CCA seurat/]);

	my $buf = '';
	open my $fh, '>', \$buf or die $!;
	my $n = $check->print_errors($fh);
	close $fh;

	is($n, 2, 'print_errors returns error count');
	like($buf, qr/\[Error\]/, 'print_errors prints [Error] marker');
	like($buf, qr/must be one of/, 'print_errors contains error detail');

	my $clean = new_check();
	my $buf2 = '';
	open my $fh2, '>', \$buf2 or die $!;
	is($clean->print_errors($fh2), 0, 'print_errors returns 0 when clean');
	close $fh2;
};

subtest 'check prints to STDERR and dies cleanly' => sub {
	my $check = new_check();
	$check->require('no_such_key');

	my $err_buf = '';
	open my $err_fh, '>', \$err_buf or die $!;
	local *STDERR = $err_fh;

	my $died = eval { $check->check(); 1; };
	ok(!$died, 'check() dies on errors');
	like($err_buf, qr/\[Error\]/, 'check() prints errors to STDERR');
	unlike($err_buf, qr/at \S+ line \d+/, 'default check() has no stack trace');
};

subtest 'check with stack option' => sub {
	my $check = new_check();
	$check->require('no_such_key');

	my $died = eval { $check->check({ stack => 1 }); 1; };
	ok(!$died, 'check({stack => 1}) dies on errors');
	like($@, qr/Check\.pm/, 'stack trace present with stack option');
	like($@, qr/no_such_key/, 'error detail present in message');
};

subtest 'enum' => sub {
	my $check = new_check();

	ok($check->enum(['Analysis', 'integration', 'method'], [qw/harmony CCA/]),
		'valid enum value passes');
	ok(!$check->enum(['Analysis', 'integration', 'method'], [qw/CCA seurat/]),
		'invalid enum value fails');

	ok($check->enum(['Analysis', 'no_such_key'], [qw/a b/]),
		'absent enum value is skipped (not required)');
};

subtest 'range' => sub {
	my $check = new_check();

	ok($check->range(['Analysis', 'cluster', 'resolution'], { gt => 0 }), '0.5 > 0 passes');
	ok(!$check->range(['Analysis', 'cluster', 'resolution'], { gt => 1 }), '0.5 > 1 fails');
	ok($check->range(['Analysis', 'cluster', 'resolution'], { ge => 0.5, le => 1 }), 'bounds pass');
	ok(!$check->range(['Analysis', 'cluster', 'resolution'], { lt => 0.5 }), '0.5 < 0.5 fails');

	ok(!$check->range(['experiment_design', 'samples', 'b', 'expected_cell'], { gt => 0 }),
		'non-numeric value fails range');
};

subtest 'value type checks' => sub {
	my $check = new_check();

	ok($check->is_number(['experiment_design', 'samples', 'a', 'expected_cell']), 'int is a number');
	ok(!$check->is_number(['experiment_design', 'samples', 'b', 'expected_cell']), '"abc" is not a number');
	ok($check->is_int(['experiment_design', 'samples', 'a', 'expected_cell']), '1000 is an int');
	ok(!$check->is_int(['Analysis', 'cluster', 'resolution']), '0.5 is not an int');

	ok($check->is_bool(['Analysis', 'RNAVelocity']), '1 is bool');
	ok($check->is_bool('no_such'), 'absent value skipped');
	my $bool_conf = Eula::Check->new({ data => { x => 'yes', y => 'TRUE', z => 0 } });
	ok($bool_conf->is_bool('x') && $bool_conf->is_bool('y') && $bool_conf->is_bool('z'),
		'yes/TRUE/0 accepted as bool');

	ok($check->is_array(['experiment_design', 'sample_order']), 'list is array');
	ok(!$check->is_array(['experiment_design', 'ref']), 'scalar is not array');
	ok($check->is_hash(['experiment_design', 'samples']), 'nested map is hash');
	ok($check->is_scalar('species'), 'scalar passes is_scalar');
	ok(!$check->is_scalar(['experiment_design', 'samples']), 'hash fails is_scalar');
};

subtest 'file / dir / path_exists' => sub {
	my $check = new_check();

	ok($check->dir(['experiment_design', 'ref']), 'existing dir passes');
	ok($check->file(['experiment_design', 'samples', 'a', 'exp_file']), 'existing file passes');
	ok(!$check->file(['experiment_design', 'ref']), 'dir is not a file');
	ok(!$check->dir(['experiment_design', 'samples', 'a', 'exp_file']), 'file is not a dir');
	ok($check->file('no_such'), 'absent value skipped');

	# array value: one good + one bad -> fails, bad path mentioned in message
	my $check2 = new_check();
	ok(!$check2->dir(['experiment_design', 'samples', 'b', 'dirs']), 'array with a bad dir fails');
	like($check2->message(), qr/not_exist/, 'message mentions the bad path');

	# relative path resolved against base_dir
	my $check3 = new_check();
	ok($check3->file('mito_list'), 'relative file resolved via base_dir');
	ok(!$check3->dir('mito_list'), 'file is not a dir via base_dir');
};

subtest 'nonempty' => sub {
	my $check = new_check();

	ok($check->nonempty('species'), 'non-empty scalar passes');
	ok($check->nonempty(['experiment_design', 'samples']), 'non-empty hash passes');
	ok(!$check->nonempty(['experiment_design', 'samples', 'a', 'empty_list']), 'empty array fails');
	ok($check->nonempty(['experiment_design', 'samples', 'a', 'no_such']), 'missing key skipped');
};

subtest 'dotted keys via arrayref path' => sub {
	my $check = new_check();
	ok($check->is_bool(['Analysis', 'is.doubletfinder']), 'arrayref path handles dotted key');
	ok($check->require(['Analysis', 'is.doubletfinder']), 'require works with dotted key');
};

subtest 'error accumulation and check()' => sub {
	my $check = new_check();
	$check->require('project_id');
	$check->require('no_such_key');
	$check->enum(['Analysis', 'integration', 'method'], [qw/CCA seurat/]);
	$check->dir(['experiment_design', 'samples', 'b', 'dirs']);

	ok(!$check->is_ok(), 'is_ok false when errors exist');
	is(scalar @{$check->errors()}, 3, 'three errors collected');
	like($check->errors()->[0], qr/^\[test_conf\]/, 'errors prefixed with name');
	like($check->errors()->[1], qr/must be one of/, 'enum error message');
	like($check->errors()->[2], qr/directory/, 'dir error message');

	# STDERR is redirected only to keep the output clean; content is not asserted
	my $err_buf = '';
	open my $err_fh, '>', \$err_buf or die $!;
	local *STDERR = $err_fh;

	my $died = eval { $check->check(); 1; };
	ok(!$died, 'check() dies when errors exist');

	my $clean = new_check();
	my $ret = eval { $clean->check(); };
	ok(!$@, 'check() returns cleanly when no errors');
	is_deeply($ret, [], 'check() returns empty errors when clean');
};

subtest 'direct path checks: dir_ok / file_ok / dir_nonempty' => sub {
	my $check = Eula::Check->new({ data => {}, name => 'path_check' });

	ok($check->dir_ok($data_dir), 'existing dir passes');
	ok(!$check->dir_ok($real_file), 'file is not a dir');
	ok(!$check->dir_ok("$tmp_dir/no_such_dir"), 'missing dir fails');

	ok($check->file_ok($real_file), 'existing file passes');
	ok(!$check->file_ok($data_dir), 'dir is not a file');
	ok(!$check->file_ok("$tmp_dir/no_such_file"), 'missing file fails');

	ok($check->file_ok($real_file, { nonempty => 1 }), 'non-empty file passes nonempty');
	my $empty_file = "$data_dir/empty.txt";
	open my $ef, '>', $empty_file or die $!;
	close $ef;
	ok(!$check->file_ok($empty_file, { nonempty => 1 }), 'empty file fails nonempty');

	ok($check->dir_nonempty($data_dir), 'non-empty dir passes');
	my $empty_dir = "$tmp_dir/empty_dir";
	mkdir $empty_dir;
	ok(!$check->dir_nonempty($empty_dir), 'empty dir fails');
	ok(!$check->dir_nonempty("$tmp_dir/no_such_dir"), 'missing dir fails nonempty');

	my $bad = Eula::Check->new({ data => {}, name => 'path_check' });
	ok(!$bad->dir_ok(''), 'empty path fails');
	like($bad->message(), qr/must not be empty/, 'empty path reported');
};

subtest 'dir_has checks children and accumulates errors' => sub {
	my $check = Eula::Check->new({ data => {}, name => 'path_check' });

	# 任意类型子项
	ok($check->dir_has($data_dir, 'sample.txt'), 'child file exists');
	ok($check->dir_has($data_dir, 'genes'), 'child dir exists');

	# type => file / dir
	ok($check->dir_has($data_dir, { type => 'file' }, 'sample.txt'), 'typed file passes');
	ok(!$check->dir_has($data_dir, { type => 'file' }, 'genes'), 'dir fails type=file');
	ok($check->dir_has($data_dir, { type => 'dir' }, 'genes'), 'typed dir passes');
	ok(!$check->dir_has($data_dir, { type => 'dir' }, 'sample.txt'), 'file fails type=dir');

	# 缺失子项 / 父目录不存在
	ok(!$check->dir_has($data_dir, 'no_such_child'), 'missing child fails');
	like($check->message(), qr/no_such_child/, 'message mentions missing child');
	ok(!$check->dir_has("$tmp_dir/no_such_dir", 'x'), 'missing parent dir fails');

	# nonempty：空文件 / 空子目录
	my $empty_file = "$data_dir/empty.txt";
	ok(!$check->dir_has($data_dir, { type => 'file', nonempty => 1 }, 'empty.txt'),
		'empty child file fails nonempty');
	my $empty_sub = "$data_dir/empty_sub";
	mkdir $empty_sub;
	ok(!$check->dir_has($data_dir, { type => 'dir', nonempty => 1 }, 'empty_sub'),
		'empty child dir fails nonempty');

	# 全部满足则无错误
	my $ok_check = Eula::Check->new({ data => {}, name => 'path_check' });
	ok($ok_check->dir_has($data_dir, { type => 'file', nonempty => 1 }, 'sample.txt'),
		'non-empty child file passes');
	ok($ok_check->dir_has($data_dir, { type => 'dir' }, 'genes'), 'child dir passes');
	ok($ok_check->is_ok(), 'clean when children all ok');

	# 错误累积机制：errors() / is_ok() / check() 可用
	my $acc = Eula::Check->new({ data => {}, name => 'acc' });
	$acc->dir_ok("$tmp_dir/no_such_dir");
	$acc->dir_has($data_dir, { type => 'file', nonempty => 1 }, 'empty.txt');
	ok(!$acc->is_ok(), 'is_ok false after direct path failures');
	is(scalar @{$acc->errors()}, 2, 'two errors collected');
	like($acc->errors()->[0], qr/^\[acc\]/, 'errors prefixed with name');
	my $died = eval { $acc->check(); 1; };
	ok(!$died, 'check() dies on direct path failures');
};

done_testing;
