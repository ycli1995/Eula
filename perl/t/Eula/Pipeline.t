use strict;
use warnings;
use Test::More;
use FindBin qw($Bin);
use lib "$Bin/../../lib";
use Eula::Pipeline;
use Eula::Check;
use File::Temp qw(tempdir);

sub write_yaml {
	my ($file, $text) = @_;
	open my $fh, '>', $file or die $!;
	print $fh $text;
	close $fh;
}

sub read_file {
	my ($file) = @_;
	open my $fh, '<', $file or die $!;
	local $/;
	my $content = <$fh>;
	close $fh;
	return $content;
}

sub run_foo {
	my $p = shift;
	$p->add_step(
		name     => 'foo',
		executor => 'sh',
		steps => [
			{ name => 'bar1', commands => \&sub_bar1 },
			{ name => 'bar2', commands => \&sub_bar2 },
		],
	);
}

sub sub_bar1 {
	my $p = shift;
	$p->dirs->add('dir1', { mkdir => 1 });
	$p->clean->add_clean($p->path('dir1') . '/foobar1.txt');
	return ['touch ' . $p->path('dir1') . '/foobar1.txt'];
}

sub sub_bar2 {
	my $p = shift;
	$p->dirs->add('dir2', { mkdir => 1 });
	$p->upload->add('ln -sf ' . $p->path('dir2') . '/foobar2.txt ' . $p->path('upload'));
	return ['touch ' . $p->path('dir2') . '/foobar2.txt'];
}

sub run_norun {
	my $p = shift;
	$p->add_step(
		name     => 'nr',
		executor => 'sh',
		steps => [
			{ name => 'a', commands => \&sub_bar1 },
			{ name => 'b', commands => \&sub_bar2, norun => 1 },
		],
	);
}

sub run_mixed {
	my $p = shift;
	$p->add_step(
		name     => 'mixed',
		executor => 'bash',
		steps => [
			{ name => 'a', commands => \&sub_single, executor => '/opt/qsub -q all.q -l mf=20G' },
			{ name => 'b', commands => \&sub_single },   # 继承 bash
		],
	);
}

sub run_default_executor {
	my $p = shift;
	$p->add_step(
		name  => 'def',
		steps => [
			{ name => 'a', commands => \&sub_single },
		],
	);
}

sub run_ten_steps {
	my $p = shift;
	for my $i (1 .. 10) {
		$p->add_step(
			name     => "s$i",
			executor => 'sh',
			steps => [
				{ name => 'a', commands => \&sub_single },
			],
		);
	}
}

sub sub_single {
	my $p = shift;
	return [ 'echo hi' ];
}

subtest 'full run generates scripts' => sub {
	my $tmp_dir = tempdir(CLEANUP => 1);
	write_yaml("$tmp_dir/conf.yaml", "version : '1.0'\nproject_id : TEST_1\n");

	my $p = Eula::Pipeline->new({
		argv           => [ "$tmp_dir/conf.yaml", "$tmp_dir/out" ],
		version_policy => { '1.0' => undef },
		soft           => { perl => $^X },
		clean          => 1,
		no_record      => 1,
	});

	is($p->run(\&run_foo), $p, 'run returns self');
	is($p->conf->{project_id}, 'TEST_1', 'conf loaded');

	ok(-d "$tmp_dir/out/shell", 'shell dir created');
	ok(-d "$tmp_dir/out/shell/step", 'step dir created');
	ok(-d "$tmp_dir/out/shell/Step1", 'Step1 dir created');

	ok(-e "$tmp_dir/out/shell/Step1/1.bar1.sh", 'step script 1 written');
	ok(-e "$tmp_dir/out/shell/Step1/2.bar2.sh", 'step script 2 written');

	my $step1 = read_file("$tmp_dir/out/shell/Step1/1.bar1.sh");
	like($step1, qr{^#!/bin/bash\n}, 'step script shebang');
	like($step1, qr{touch \S+dir1/foobar1\.txt}, 'step1 contains command');

	ok(-e "$tmp_dir/out/shell/step/TEST_1_Step1_foo.sh", 'run script written');
	my $run = read_file("$tmp_dir/out/shell/step/TEST_1_Step1_foo.sh");
	like($run, qr{sh \S+/Step1/1\.bar1\.sh}, 'run script submits step1');
	like($run, qr{sh \S+/Step1/2\.bar2\.sh}, 'run script submits step2');

	ok(-e "$tmp_dir/out/shell/ALLSTEP.sh", 'ALLSTEP written');
	my $all = read_file("$tmp_dir/out/shell/ALLSTEP.sh");
	like($all, qr{sh \S+/step/TEST_1_Step1_foo\.sh}, 'ALLSTEP submits run script');

	ok(-e "$tmp_dir/out/shell/All_steps.sh", 'All_steps written');

	ok(-e "$tmp_dir/out/shell/TEST_1.pipeout.clear.sh", 'clean script written');
	my $clear = read_file("$tmp_dir/out/shell/TEST_1.pipeout.clear.sh");
	like($clear, qr{rm -rf \S+dir1/foobar1\.txt}, 'clean contains rm');

	is_deeply([$p->upload->dump()], [
		"rm -rf $tmp_dir/out/upload/*",
		"mkdir -p $tmp_dir/out/upload",
		"ln -sf $tmp_dir/out/dir2/foobar2.txt $tmp_dir/out/upload",
	], 'upload commands accumulated');
};

subtest 'clean flag=2 requires public dirs' => sub {
	my $tmp_dir = tempdir(CLEANUP => 1);

	# flag=2 但未提供公共目录：直接报错（不再静默跳过/依赖硬编码默认值）
	my $clean = Eula::Pipeline::Clean->new({ name => 'T' });
	my $died = eval { $clean->output($tmp_dir, 2); 1; };
	ok(!$died, 'flag=2 without public dir dies');
	like("$@", qr/<public> dir is required/, 'reports missing public dir');

	# flag=2 提供了公共目录：正常写入并复制
	my $pub = tempdir(CLEANUP => 1);
	$clean = Eula::Pipeline::Clean->new({
		name   => 'T',
		public => { dir => $pub, deep => "$pub/deep" },
	});
	$clean->add_clean("$tmp_dir/foo.txt");
	my $ok = eval { $clean->output($tmp_dir, 2); 1; };
	ok($ok, 'flag=2 with public dirs succeeds');
	ok(-e "$tmp_dir/T.pipeout.clear.sh", 'local clear script written');
	ok(-e "$pub/T.pipeout.clear.sh", 'clear script copied to public dir');
};

subtest 'default project_id applied' => sub {
	my $tmp_dir = tempdir(CLEANUP => 1);
	write_yaml("$tmp_dir/conf.yaml", "version : '1.0'\n");

	my $p = Eula::Pipeline->new({
		argv           => [ "$tmp_dir/conf.yaml", "$tmp_dir/out" ],
		version_policy => { '1.0' => undef },
		no_record      => 1,
		clean          => 0,
	});
	$p->run(\&run_foo);

	is($p->conf->{project_id}, 'GDR0000_std_1', 'default project_id applied');
	ok(-e "$tmp_dir/out/shell/step/GDR0000_std_1_Step1_foo.sh", 'run script uses default id');
};

subtest 'unsupported version dies' => sub {
	my $tmp_dir = tempdir(CLEANUP => 1);
	write_yaml("$tmp_dir/conf.yaml", "version : '9.9'\nproject_id : T\n");

	my $p = Eula::Pipeline->new({
		argv           => [ "$tmp_dir/conf.yaml", "$tmp_dir/out" ],
		version_policy => { '1.0' => undef },
		no_record      => 1,
		clean          => 0,
	});
	my $died = eval { $p->run(\&run_foo); 1; };
	ok(!$died, 'unsupported version dies');
};

subtest 'check callback stops on failure' => sub {
	my $tmp_dir = tempdir(CLEANUP => 1);
	write_yaml("$tmp_dir/conf.yaml", "version : '1.0'\n");   # 缺 project_id

	my $p = Eula::Pipeline->new({
		argv           => [ "$tmp_dir/conf.yaml", "$tmp_dir/out" ],
		version_policy => { '1.0' => undef },
		check => sub {
			my ($conf) = @_;
			my $check = Eula::Check->new({ data => $conf, name => 't' });
			$check->require('project_id');
			$check->check();   # 有错即 die
		},
		no_record => 1,
		clean     => 0,
	});
	my $died = eval { $p->run(\&run_foo); 1; };
	ok(!$died, 'check callback failure stops pipeline');
};

subtest 'missing software stops pipeline' => sub {
	my $tmp_dir = tempdir(CLEANUP => 1);
	write_yaml("$tmp_dir/conf.yaml", "version : '1.0'\nproject_id : T\n");

	my $p = Eula::Pipeline->new({
		argv => [ "$tmp_dir/conf.yaml", "$tmp_dir/out" ],
		soft      => { nope => '/no/such/file' },
		no_record => 1,
		clean     => 0,
	});
	my $died = eval { $p->run(\&run_foo); 1; };
	ok(!$died, 'missing software stops pipeline');
};

subtest 'norun writes script but skips submit' => sub {
	my $tmp_dir = tempdir(CLEANUP => 1);
	write_yaml("$tmp_dir/conf.yaml", "version : '1.0'\nproject_id : TEST_1\n");

	my $p = Eula::Pipeline->new({
		argv => [ "$tmp_dir/conf.yaml", "$tmp_dir/out" ],
		no_record => 1,
		clean     => 0,
	});
	$p->run(\&run_norun);

	ok(-e "$tmp_dir/out/shell/Step1/2.b.sh", 'norun step script still written');
	my $run = read_file("$tmp_dir/out/shell/step/TEST_1_Step1_nr.sh");
	like($run, qr{1\.a\.sh}, 'normal step submitted');
	unlike($run, qr{2\.b\.sh}, 'norun step not submitted');
};

subtest 'executor at step and sub-step level with inheritance' => sub {
	my $tmp_dir = tempdir(CLEANUP => 1);
	write_yaml("$tmp_dir/conf.yaml", "version : '1.0'\nproject_id : TEST_1\n");

	my $p = Eula::Pipeline->new({
		argv => [ "$tmp_dir/conf.yaml", "$tmp_dir/out" ],
		no_record => 1,
		clean     => 0,
	});
	$p->run(\&run_mixed);

	my $run = read_file("$tmp_dir/out/shell/step/TEST_1_Step1_mixed.sh");
	like($run, qr{^/opt/qsub -q all\.q -l mf=20G \S+/1\.a\.sh > \S+\.log 2>&1}m,
		'sub-step with its own executor');
	like($run, qr{^bash \S+/2\.b\.sh > \S+\.log 2>&1}m,
		'sub-step inherits step-level executor');

	my $all = read_file("$tmp_dir/out/shell/ALLSTEP.sh");
	like($all, qr{^bash \S+TEST_1_Step1_mixed\.sh > \S+\.log 2>&1}m,
		'step-level executor used for run script');
};

subtest 'pipeline default executor' => sub {
	my $tmp_dir = tempdir(CLEANUP => 1);
	write_yaml("$tmp_dir/conf.yaml", "version : '1.0'\nproject_id : TEST_1\n");

	my $p = Eula::Pipeline->new({
		argv      => [ "$tmp_dir/conf.yaml", "$tmp_dir/out" ],
		no_record => 1,
		clean     => 0,
		executor  => 'bash',
	});
	$p->run(\&run_default_executor);

	my $run = read_file("$tmp_dir/out/shell/step/TEST_1_Step1_def.sh");
	like($run, qr{^bash \S+/1\.a\.sh > \S+\.log 2>&1}m, 'pipeline default executor used');

	my $all = read_file("$tmp_dir/out/shell/ALLSTEP.sh");
	like($all, qr{^bash \S+TEST_1_Step1_def\.sh}m, 'pipeline default executor for run script');
};

subtest 'step numbering: Step1..Step9 then Step10' => sub {
	my $tmp_dir = tempdir(CLEANUP => 1);
	write_yaml("$tmp_dir/conf.yaml", "version : '1.0'\nproject_id : TEST_1\n");

	my $p = Eula::Pipeline->new({
		argv => [ "$tmp_dir/conf.yaml", "$tmp_dir/out" ],
		no_record => 1,
		clean     => 0,
	});
	$p->run(\&run_ten_steps);

	ok(-d "$tmp_dir/out/shell/Step1", 'Step1 dir created');
	ok(-d "$tmp_dir/out/shell/Step9", 'Step9 dir created');
	ok(-d "$tmp_dir/out/shell/Step10", 'Step10 dir created after Step9');
	ok(!-d "$tmp_dir/out/shell/Step0", 'no Step0');

	ok(-e "$tmp_dir/out/shell/step/TEST_1_Step1_s1.sh", 'first run script uses Step1');
	ok(-e "$tmp_dir/out/shell/step/TEST_1_Step10_s10.sh", 'tenth run script uses Step10');
};

subtest 'command-line options parsing' => sub {
	my $tmp_dir = tempdir(CLEANUP => 1);
	write_yaml("$tmp_dir/conf.yaml", "version : '1.0'\nproject_id : TEST_1\n");

	my $p = Eula::Pipeline->new({
		argv => [
			'--sample', 'S1', '--force', '--threads=8',
			"$tmp_dir/conf.yaml", "$tmp_dir/out",
		],
		options => {
			'sample=s'    => undef,
			'force'       => 0,
			'threads|t=i' => 4,
		},
		no_record => 1,
		clean     => 0,
	});

	is($p->opt('sample'), 'S1', 'string option parsed');
	is($p->opt('force'), 1, 'flag option parsed');
	is($p->opt('threads'), 8, 'integer option parsed');
	is_deeply($p->options(), { sample => 'S1', force => 1, threads => 8 }, 'options hash');

	$p->run(\&run_foo);
	ok(-d "$tmp_dir/out/shell", 'outdir taken from positional arg');
};

subtest 'options default values' => sub {
	my $tmp_dir = tempdir(CLEANUP => 1);
	write_yaml("$tmp_dir/conf.yaml", "version : '1.0'\nproject_id : TEST_1\n");

	my $p = Eula::Pipeline->new({
		argv    => [ "$tmp_dir/conf.yaml", "$tmp_dir/out" ],
		options => { 'threads|t=i' => 4, 'force' => 0 },
		no_record => 1,
		clean     => 0,
	});

	is($p->opt('threads'), 4, 'default used when option not given');
	is($p->opt('force'), 0, 'flag default 0 when not given');
};

subtest 'empty argv prints usage' => sub {
	my $buf = '';
	open my $fh, '>', \$buf;
	local *STDOUT = $fh;

	my $died = eval {
		Eula::Pipeline->new({
			argv    => [],   # @ARGV 为空数组
			options => { 'sample=s' => undef, 'force' => 0 },
		});
		1;
	};
	ok(!$died, 'empty argv dies');
	like($buf, qr/^Usage: perl \S+ .*<conf\.yaml> <outdir>$/m, 'usage line printed');
	like($buf, qr/\[--force\]/, 'usage includes boolean option');
	like($buf, qr/\[--sample <value>\]/, 'usage includes value option');

	# 未声明任何选项时，usage 无选项占位
	my $buf2 = '';
	open my $fh2, '>', \$buf2;
	local *STDOUT = $fh2;
	my $died2 = eval {
		Eula::Pipeline->new({ argv => [] });
		1;
	};
	ok(!$died2, 'empty argv dies with no declared options');
	like($buf2, qr/^Usage: perl \S+ <conf\.yaml> <outdir>$/m, 'usage without options');

	# 触发条件是 @ARGV 为空数组，而非 conf_file 缺失：
	# 即使显式传入 conf_file，只要 argv 为空也会打印用法帮助
	my $buf3 = '';
	open my $fh3, '>', \$buf3;
	local *STDOUT = $fh3;
	my $died3 = eval {
		Eula::Pipeline->new({
			argv      => [],   # @ARGV 为空数组
			conf_file => 'conf.yaml',   # 显式传入 conf_file
		});
		1;
	};
	ok(!$died3, 'empty argv dies even with explicit conf_file');
	like($buf3, qr/^Usage: perl \S+ .*<conf\.yaml> <outdir>$/m, 'usage printed for empty argv with conf_file');
};

subtest 'invalid option dies' => sub {
	my $tmp_dir = tempdir(CLEANUP => 1);

	my $died = eval {
		Eula::Pipeline->new({
			argv    => [ '--bad-option', "$tmp_dir/conf.yaml", "$tmp_dir/out" ],
			options => { 'sample=s' => undef },
			no_record => 1,
			clean     => 0,
		});
		1;
	};
	ok(!$died, 'unknown option dies');

	my $died2 = eval {
		Eula::Pipeline->new({
			argv    => [ 'a', 'b', 'c' ],   # 多余位置参数
			no_record => 1,
			clean     => 0,
		});
		1;
	};
	ok(!$died2, 'extra positional arguments die');
};

done_testing;
