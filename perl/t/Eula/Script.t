use strict;
use warnings;
use Test::More;
use FindBin qw($Bin);
use lib "$Bin/../../lib";
use Eula::Script;
use File::Temp qw(tempdir);

sub read_file {
	my ($file) = @_;
	open my $fh, '<', $file or die $!;
	local $/;
	my $content = <$fh>;
	close $fh;
	return $content;
}

sub write_raw {
	my ($file, $text) = @_;
	open my $fh, '>', $file or die $!;
	print $fh $text;
	close $fh;
}

subtest 'write with shebang and set -e' => sub {
	my $tmp_dir = tempdir(CLEANUP => 1);
	my $file = "$tmp_dir/run.sh";

	my $script = Eula::Script->new({
		file => $file,
		cmds => ['touch a.txt', 'echo done'],
	});
	$script->write();

	ok(-e $file, 'file created');
	my $content = read_file($file);
	like($content, qr{^#!/bin/bash\n}, 'shebang first');
	like($content, qr{^set -e\n}m, 'set -e present');
	like($content, qr{touch a\.txt\n}, 'command 1 written');
	like($content, qr{echo done\n}, 'command 2 written');
};

subtest 'comment and undef commands are filtered' => sub {
	my $tmp_dir = tempdir(CLEANUP => 1);
	my $file = "$tmp_dir/run.sh";

	my $script = Eula::Script->new({
		file => $file,
		cmds => ['# commented command', 'echo real', undef, 'set -e'],
	});
	$script->write();

	my $content = read_file($file);
	unlike($content, qr{commented command}, 'comment line filtered out');
	like($content, qr{echo real\n}, 'real command written');
	unlike($content, qr/\n\n\n/, 'no blank line from undef command');
};

subtest 'skip_patterns passed through' => sub {
	my $tmp_dir = tempdir(CLEANUP => 1);
	my $file = "$tmp_dir/run.sh";

	my $script = Eula::Script->new({
		file => $file,
		cmds => ['rm -rf /tmp/a', 'echo hi'],
		opts => { skip_patterns => ['rm -rf'] },
	});
	$script->write();

	my $content = read_file($file);
	unlike($content, qr{rm -rf}, 'skip_patterns command removed');
	like($content, qr{echo hi\n}, 'other command kept');
};

subtest 'read from existing script' => sub {
	my $tmp_dir = tempdir(CLEANUP => 1);
	my $file = "$tmp_dir/run.sh";

	write_raw($file, "#!/bin/bash\nset -e\n\necho hello\n# comment\ntouch x\n");

	my $script = Eula::Script->new({ file => $file, read => 1 });
	is_deeply($script->commands(), ['echo hello', 'touch x'],
		'read filters shebang/set -e/comment/blank');
};

subtest 'write then read round trip' => sub {
	my $tmp_dir = tempdir(CLEANUP => 1);
	my $file = "$tmp_dir/run.sh";

	my $script = Eula::Script->new({
		file => $file,
		cmds => ['echo hello', 'touch x'],
	});
	$script->write();

	my $read = Eula::Script->new({ file => $file, read => 1 });
	is_deeply($read->commands(), ['echo hello', 'touch x'], 'round trip preserves commands');
};

subtest 'accessors and new validation' => sub {
	my $script = Eula::Script->new({ file => 'x.sh', cmds => ['a'] });
	is($script->file(), 'x.sh', 'file accessor');
	is_deeply($script->commands(), ['a'], 'commands accessor');

	my $died = eval { Eula::Script->new({ cmds => [] }); 1; };
	ok(!$died, 'new dies without file');

	my $died2 = eval { Eula::Script->new({ file => 'x.sh', cmds => 'not array' }); 1; };
	ok(!$died2, 'new dies when cmds is not an array');

	my $died3 = eval { Eula::Script->new({ file => '/no/such/file.sh', read => 1 }); 1; };
	ok(!$died3, 'read dies when file does not exist');
};

done_testing;
