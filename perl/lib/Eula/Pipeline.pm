package Eula::Pipeline;

use strict;
use warnings;

use File::Spec;
use File::Path qw/make_path/;
use File::Basename qw/basename/;
use File::Copy qw/copy move/;
use File::Glob qw/bsd_glob/;
use Getopt::Long;

use Eula::Utils::ReadWrite qw/read_yaml/;
use Eula::Utils::DEBUG qw/check_ref stop ftime message/;
use Eula::DIR;
use Eula::Script;

our $Version = '0.1';

our $DefaultProjectID = 'DEMO_std_1';

sub new {
	my ($class, $opts) = @_;
	my $self = bless {}, $class;
	$self->init($opts);
	return $self;
}

sub init {
	my ($self, $opts) = @_;
	$opts //= {};

	$self->{_conf_file}      = $opts->{conf_file};
	$self->{_outdir}         = $opts->{outdir};
	$self->{_version_policy} = $opts->{version_policy};
	$self->{_check}          = $opts->{check};
	$self->{_soft}           = $opts->{soft};
	$self->{_clean}          = $opts->{clean} // 0;
	$self->{_clean_dir}      = $opts->{clean_dir};       # flag=2 时必需（无默认值，外部传入）
	$self->{_clean_deep_dir} = $opts->{clean_deep_dir};  # flag=2 时必需（无默认值，外部传入）
	$self->{_no_record}      = $opts->{no_record} // 0;
	$self->{_record_file}    = $opts->{record_file};   # 统一调用日志文件（可选，未设置则不记录）
	$self->{_verbose}        = $opts->{verbose}   // 0;
	$self->{_auto_pipe}      = $opts->{auto_pipe} // 0;   # 预留：当前仅保存，流程逻辑未使用
	$self->{_executor}       = $opts->{executor} // 'sh';
	$self->{_save_steps}     = $opts->{save_steps} // 0;
	$self->{_start_step}     = $opts->{start_step} // 1;
	$self->{_steps}          = $opts->{steps};
	$self->{_allow_empty_steps} = $opts->{allow_empty_steps} // 0;

	$self->{_options_spec} = $opts->{options} // {};
	check_ref($self->{_options_spec}, 'HASH');
	$self->{_opts} = {};
	$self->{_argv} = $opts->{argv} // \@ARGV;

	# @ARGV 为空数组（无命令行参数）：直接打印用法帮助，而不是校验 conf_file 是否缺失。
	# 注意：须在 _parse_argv 之前捕获——解析会消费位置参数，之后 _argv 恒为空。
	my $argv_empty = !@{$self->{_argv}};

	$self->_parse_argv();

	if ($argv_empty || !defined $self->{_conf_file}) {
		$self->usage();   # 打印用法帮助到命令行
		die "ERROR: <conf.yaml> is required.\n";
	}

	$self->{_conf_file} = File::Spec->rel2abs($self->{_conf_file});
	$self->{_outdir}    = File::Spec->rel2abs($self->{_outdir} // './pipe_out');

	$self->{_step_counter}  = 0;
	$self->{_allstep_lines} = [];

	return $self;
}

# 解析命令行（$self->{_argv}，默认 @ARGV）：
#   - 流程自定义选项：由构造时 <options> 声明（Getopt::Long 格式）
# 剩余位置参数依次填充 conf_file / outdir（未显式给出时）。
sub _parse_argv {
	my ($self) = @_;

	my $argv = $self->{_argv};

	# 先初始化所有声明选项的默认值（无论是否有命令行参数）
	for my $spec (keys %{$self->{_options_spec}}) {
		$self->{_opts}{ $self->_spec_key($spec) } = $self->{_options_spec}{$spec};
	}

	return unless (@{$argv});

	my %getopts;
	for my $spec (keys %{$self->{_options_spec}}) {
		$getopts{$spec} = \$self->{_opts}{ $self->_spec_key($spec) };
	}

	Getopt::Long::GetOptionsFromArray($argv, %getopts)
		or stop('Eula::Pipeline: invalid command-line options.');

	$self->{_conf_file} //= File::Spec->rel2abs(shift @{$argv}) if (@{$argv});
	$self->{_outdir}    //= File::Spec->rel2abs(shift @{$argv}) if (@{$argv});

	stop('Eula::Pipeline: unexpected extra arguments: ' . join(' ', @{$argv}))
		if (@{$argv});
}

# 从 Getopt::Long spec 中提取选项名（取第一个名字并去掉类型后缀）：
#   'sample=s'    -> 'sample'
#   'threads|t=i' -> 'threads'
sub _spec_key {
	my ($self, $spec) = @_;

	my $key = (split /\|/, $spec)[0];
	$key =~ s/[=:].*$//;   # 去掉 Getopt::Long 类型后缀（如 =s、:i）
	return $key;
}

# 打印命令行用法帮助（@ARGV 为空数组，即无命令行参数时自动调用）。
# 选项占位由构造时 <options> 的 spec 自动生成。
sub usage {
	my ($self, $fh) = @_;
	$fh //= *STDOUT;

	my $script = $0 || 'some_pipeline.pl';
	my @opts = map { $self->_option_usage($_) } sort keys %{$self->{_options_spec}};
	my $opts = @opts ? join(' ', @opts) . ' ' : '';

	print $fh "Usage: perl $script ${opts}<conf.yaml> <outdir>\n";
}

# 把单个 Getopt::Long spec 渲染成用法片段：
#   'force'       -> [--force]
#   'sample=s'    -> [--sample <value>]
#   'threads|t=i' -> [-t <value>|--threads <value>]
sub _option_usage {
	my ($self, $spec) = @_;

	my @names = split /\|/, $spec;
	my $type = '';
	if ($names[-1] =~ s/([=:][sif])$//) {
		$type = $1;
	}

	my @parts = map {
		(length($_) == 1 ? '-' : '--') . $_
	} @names;

	my $body = join '|', @parts;
	if ($type =~ /^=/) {
		return "[$body <value>]";
	}
	if ($type =~ /^:/) {
		return "[${body}[=<value>]]";
	}
	return "[$body]";
}

##########################
###### 运行时状态 ########
##########################

sub conf   { return $_[0]->{_conf} }
sub soft   { return $_[0]->{_soft} }
sub dirs   { return $_[0]->{_dirs} }
sub clean  { return $_[0]->{_clean_obj} }
sub upload { return $_[0]->{_upload_obj} }
sub path   { my ($self, @names) = @_; return $self->{_dirs}->path(@names); }

sub opt {
	my ($self, $name) = @_;
	return $self->{_opts}{$name};
}

sub options {
	my ($self) = @_;
	return $self->{_opts};
}

sub run {
	my ($self, @steps) = @_;

	@steps = @{$self->{_steps}} if (!@steps && $self->{_steps});
	stop('Eula::Pipeline: no steps to run.')
		unless ($self->{_allow_empty_steps} || @steps);

	$self->{_step_counter}  = 0;
	$self->{_allstep_lines} = [];

	$self->load_config();
	$self->init_dirs();
	$self->init_upload();
	$self->init_clean();
	$self->backup_shell();

	$self->generate_allstep(@steps);
	$self->output_clean();
	$self->record() unless $self->{_no_record};

    message("Running", "Pipeline initialized.");
	return $self;
}

##########################
###### 配置加载 ##########
##########################

sub load_config {
	my ($self) = @_;

    message("Running", "Reading config file: $self->{_conf_file}");
	my $conf = read_yaml($self->{_conf_file});

	$self->_check_version($conf) if ($self->{_version_policy});

	# 配置校验回调：负责在失败时 die（典型用法是 Eula::Check->check()），
	# 成功时正常返回即可，返回值不被当作错误指示。
    $conf->{project_id} //= $DefaultProjectID;
	if ($self->{_check}) {
        message("Running", "Checking config.");
		$self->{_check}->($conf);
	}
	if ($self->{_verbose}) {
		use Data::Dumper;
		print Dumper($conf);
	}

	$self->_check_soft() if ($self->{_soft});

	$self->{_conf} = $conf;
	return $conf;
}

# version_policy: { version => undef（支持）| 脚本路径（跳转）}
sub _check_version {
	my ($self, $conf) = @_;

	my $version = $conf->{version};
	return unless (defined $version && $version ne '');

	my $policy = $self->{_version_policy};
	if (!exists $policy->{$version}) {
		stop("Eula::Pipeline: unsupported config version <$version>; "
			. 'supported: ' . join(', ', map { "v$_" } sort keys %{$policy}) . '.');
	}

	my $redirect = $policy->{$version};
	if ($redirect) {
		my $cmd = join(' ', $^X, $redirect, @ARGV);
		print "[Eula::Pipeline] config v$version redirect to: $redirect\n";
		system($cmd) == 0 or stop("Eula::Pipeline: version redirect failed: $cmd");
		exit 0;
	}
	return;
}

sub _check_soft {
	my ($self) = @_;

    message("Running", "Checking software.");

	my @missing = grep { !(-s $self->{_soft}{$_}) } sort keys %{$self->{_soft}};
	stop('Eula::Pipeline: software not found: ' . join(', ', @missing)) if @missing;
	return 1;
}

##########################
###### 目录与对象 ########
##########################

sub init_dirs {
	my ($self) = @_;

    message("Running", "Initializing directories: $self->{_outdir}");

	my $dirs = Eula::DIR->new({ path => $self->{_outdir} });
	$dirs->add('shell', { mkdir => 1, ordered => 0 });
	$dirs->fd('shell')->add('step', { mkdir => 1, ordered => 0 });

	$self->{_dirs} = $dirs;
	return $dirs;
}

sub init_upload {
	my ($self) = @_;

    message("Running", "Initializing upload directory.");

	my $dirs = $self->{_dirs};
	$dirs->add('upload', { mkdir => 1, ordered => 0 });

	$self->{_upload_obj} = Eula::Pipeline::Upload->new({ node => $dirs->fd('upload') });
	return $self->{_upload_obj};
}

sub init_clean {
	my ($self) = @_;

    message("Running", "Initializing clean directory.");

	$self->{_clean_obj} = Eula::Pipeline::Clean->new({
		name   => $self->{_conf}{project_id},
		public => {
			dir  => $self->{_clean_dir},
			deep => $self->{_clean_deep_dir},
		},
	});
	return $self->{_clean_obj};
}

sub backup_shell {
	my ($self) = @_;

    message("Running", "Backing up shell scripts.");

	my $shell_dir = $self->{_dirs}->fd('shell')->path();
	return 0 unless (-d $shell_dir);

	my @shells = bsd_glob "$shell_dir/{*.sh,*/*.sh,*.out,*/*.out,*/*conf,*.log,*/*.log}";
	return 0 unless @shells;

	my ($s, $m, $h, $d, $mon, $y) = localtime(time);
	my $bak_time = sprintf '%d-%.2d-%.2d-%.2d-%.2d', $y + 1900, $mon + 1, $d, $h, $m;
	my $bak = "${shell_dir}_bak/$bak_time";
	make_path($bak);
	move($_, "$bak/" . basename($_)) for @shells;
	return 1;
}

##########################
###### 脚本生成 ##########
##########################

# add_step(name =>, executor =>, steps => [ {name, executor, commands, filename} ])
sub add_step {
	my ($self, %opts) = @_;

	my $run_name = $opts{name};
	stop('Eula::Pipeline::add_step: <name> is required.')
		unless (defined $run_name && $run_name ne '');

    message("Running", ">>>> Adding step: ", $opts{name});

	my $executor = $opts{executor} // $self->{_executor};
	my $sub_steps = $opts{steps} // [];
	$sub_steps = [ $sub_steps ] if (ref($sub_steps) eq 'HASH');
	check_ref($sub_steps, 'ARRAY');

	my $n = ++$self->{_step_counter};
	my $step = sprintf 'Step%d', $self->{_start_step} + $n - 1;

	my $shell_node = $self->{_dirs}->fd('shell');
	$shell_node->add($step, { mkdir => 1, ordered => 0 });
	my $step_node = $shell_node->fd($step);

	# 逐个写子步骤脚本并收集提交行；空命令的子步骤不产生提交行。
	# q 为子脚本编号，仅在真正写出脚本时递增（空子步骤不消耗编号）。
	my $q = 0;
	my @run_cmds;
	for my $sub (@{$sub_steps}) {
		check_ref($sub, 'HASH');

		my $s_executor = $sub->{executor} // $executor;   # 子步骤默认继承 Step 级
		my ($next_q, $submit) = $self->_write_substep($step_node, $sub, $s_executor, $q);
		$q = $next_q;
		push @run_cmds, $submit if (defined $submit);
	}
	# stop("Eula::Pipeline::add_step: no runnable commands for step <$run_name>.")
	# 	unless @run_cmds;

	my $run_shell = $shell_node->fd('step')->path()
		. "/$self->{_conf}{project_id}_${step}_${run_name}.sh";
	Eula::Script->new({ file => $run_shell, cmds => \@run_cmds })->write();

	if ($self->{_save_steps}) {
		copy($run_shell, $shell_node->path() . "/All_steps.${step}.sh");
	}

	my $cmd = $self->_submit($executor, $run_shell);
	push @{$self->{_allstep_lines}}, $cmd;
	return $cmd;
}

# 写出单个子步骤脚本，返回 (下一编号, 提交行)：
#   - 空命令：跳过（不生成脚本、不报错），编号不变，返回 ($q, undef)
#   - 正常：写出脚本并返回提交行，编号 +1，返回 ($q + 1, $submit)
sub _write_substep {
	my ($self, $step_node, $sub, $executor, $q) = @_;

	my @cmds = $self->_sub_cmds($sub);
	return ($q, undef) unless @cmds;   # 空命令：跳过该子步骤（不生成脚本、不报错）

	my $n = $q + 1;                     # 空子步骤不消耗编号，实际编号为 q+1
	my $s_name = $sub->{name} // $n;
	my $scriptname = $sub->{filename} // $step_node->path() . "/$n.$s_name.sh";

	Eula::Script->new({ file => $scriptname, cmds => \@cmds })->write();

	my $submit = $self->_submit($executor, $scriptname);
	return ($n, $submit);
}

# 解析子步骤的 <commands>（coderef 返回命令列表/数组引用，或直接数组引用）为命令列表。
sub _sub_cmds {
	my ($self, $sub) = @_;

	my $cmds = $sub->{commands};
	if (ref($cmds) eq 'CODE') {
		my @got = $cmds->($self);
		return (@got == 1 && ref($got[0]) eq 'ARRAY') ? @{$got[0]} : @got;
	}
	if (ref($cmds) eq 'ARRAY') {
		return @{$cmds};
	}
	stop('Eula::Pipeline::add_step: <commands> must be a coderef or arrayref.');
}

# 执行者字符串：由流程编写者给出完整命令前缀（如 'sh'、'/opt/qsub -q all.q -l mf=20G'）。
# 提交行统一为 "{executor} {script} > {script}.log 2>&1"。
sub _submit {
	my ($self, $executor, $script) = @_;

	stop('Eula::Pipeline::_submit: <executor> must not be empty.')
		unless (defined $executor && $executor ne '');

	return "$executor $script > $script.log 2>&1\n\n";
}

sub generate_allstep {
	my ($self, @steps) = @_;

    message("Running", "Generating ALLSTEP.sh.");

	my $shell_node = $self->{_dirs}->fd('shell');

	for my $step_sub (@steps) {
		stop('Eula::Pipeline: each step must be a coderef.')
			unless (ref $step_sub eq 'CODE');
		$self->$step_sub();
	}

	# 只生成 ALLSTEP.sh（全部 run 脚本提交命令的汇总），
	# 不再额外生成 All_steps.sh 副本。
	my $shell_dir = $shell_node->path();
	Eula::Script->new({
		file => "$shell_dir/ALLSTEP.sh",
		cmds => $self->{_allstep_lines},
	})->write();

	return $self;
}

sub output_clean {
	my ($self) = @_;

    message("Running", "Generating clean scripts.");
	my $flag = $self->{_clean};
	return unless $flag;

	my $shell_dir = $self->{_dirs}->fd('shell')->path();
	$self->{_clean_obj}->output($shell_dir, $flag);
	return 1;
}

sub record {
	my ($self) = @_;

	# 统一调用日志：仅当流程开发者显式传入 record_file 时记录（追加模式），
	# 不写入生成的流程目录（outdir）。
	return 0 unless (defined $self->{_record_file} && $self->{_record_file} ne '');

    message("Running", "Recording run info to $self->{_record_file}.");

	open my $fh, '>>', $self->{_record_file} or return 0;
	print $fh "+-+-+-+\n";
	print $fh "[", ftime(1), "][$ENV{USER}]\n";
	print $fh "$self->{_outdir}\n";
	print $fh join(' ', $^X, $0, @ARGV), "\n";
	close $fh;
	return 1;
}

##########################
###### Clean / Upload #####
##########################

package Eula::Pipeline::Clean;

use strict;
use warnings;

use File::Copy qw/copy/;

use Eula::Utils::ReadWrite qw/write_lines/;
use Eula::Utils::DEBUG qw/stop/;

sub new {
	my ($class, $opts) = @_;
	$opts //= {};
	return bless {
		_name      => $opts->{name},
		_clean     => [],
		_deepclean => [],
		_public    => $opts->{public} // {},
	}, $class;
}

sub add_clean {
	my ($self, @files) = @_;
	push @{$self->{_clean}}, map { "rm -rf $_" } @files;
	return $self;
}

sub add_deepclean {
	my ($self, @files) = @_;
	push @{$self->{_deepclean}}, map { "rm -rf $_" } @files;
	return $self;
}

# output($outdir, $flag)：flag 0=只打印；1=写本地；2=写本地并复制公共目录
sub output {
	my ($self, $outdir, $flag) = @_;
	$flag //= 1;

	if (!$outdir || $flag == 0) {
		print join("\n", @{$self->{_clean}}), "\n";
		print join("\n", @{$self->{_deepclean}}), "\n";
		return 0;
	}

	my $clear = "$outdir/$self->{_name}.pipeout.clear.sh";
	my $deep  = "$outdir/$self->{_name}.pipeout.deepclear.sh";
	write_lines($clear, $self->{_clean});
	write_lines($deep,  $self->{_deepclean});

	if ($flag == 2) {   # 与上方 $flag == 0 统一为数值比较
		# 公共目录由外部传入（new 的 public），缺失时直接报错，不静默跳过
		stop('Eula::Pipeline::Clean: <public> dir is required when flag=2.')
			unless (defined $self->{_public}{dir} && $self->{_public}{dir} ne '');
		stop('Eula::Pipeline::Clean: <public> deep is required when flag=2.')
			unless (defined $self->{_public}{deep} && $self->{_public}{deep} ne '');

		copy($clear, $self->{_public}{dir})  if (-d $self->{_public}{dir});
		copy($deep,  $self->{_public}{deep}) if (-d $self->{_public}{deep});
	}
	return 1;
}

package Eula::Pipeline::Upload;

use strict;
use warnings;

use Eula::Utils::DEBUG qw/stop/;

sub new {
	my ($class, $opts) = @_;
	$opts //= {};

	my $node = $opts->{node};
	stop('Eula::Pipeline::Upload: <node> is required.') unless ($node);

	# 通过公开方法取路径，避免直接访问 Eula::DIR 节点的私有字段
	my $path = $node->path();

	return bless {
		_node => $node,
		_cmds => [
			"rm -rf $path/*",
			"mkdir -p $path",
		],
	}, $class;
}

sub path {
	my ($self, @names) = @_;
	return $self->{_node}->path(@names);
}

sub add {
	my ($self, @cmds) = @_;
	push @{$self->{_cmds}}, @cmds;
	return $self;
}

sub dump {
	my ($self) = @_;
	return @{$self->{_cmds}};
}

1;

__END__

=encoding utf8

=head1 NAME

Eula::Pipeline - 流程编排层：读取 YAML 配置并生成流程目录与运行脚本

=head1 VERSION

Version 0.1

=head1 SYNOPSIS

    use Eula::Pipeline;
    use Eula::Check;

    # 命令行用法：
    #   perl some_pipeline.pl [options] <config.yaml> [<outdir>]
    #   options 由 <options> 声明，如 --sample <name> / --threads=8 / --force
    my $pipeline = Eula::Pipeline->new({
        options        => {                 # 流程自定义命令行选项
            'sample=s'   => undef,          #   --sample <name>
            'threads|t=i' => 4,             #   --threads=8 / -t 8
            'force'      => 0,              #   --force
        },
        conf_file      => 'conf.yaml',
        outdir         => 'out',
        version_policy => { '1.0' => undef },
        check          => \&check_conf,   # 配置校验（失败即 die）
        soft           => { perl => $^X },
        clean          => 1,
        executor       => 'sh',           # 默认执行者（可省略）
    });

    # 之后在步骤中读取：my $sample = $pipeline->opt('sample');

    $pipeline->run(\&run_prepare, \&run_analysis);

    # 流程步骤：通过 add_step 注册
    sub run_prepare {
        my $p = shift;
        $p->add_step(
            name     => 'prepare',
            executor => 'sh',
            steps => [
                { name => 'make_dirs', commands => \&sub_make_dirs },
            ],
        );
    }

=head1 DESCRIPTION

Eula::Pipeline 是流程编排层，替代旧版 C<pipetools/pipe_model.pm> 的
C<main> / C<add_step>。它负责：

=over 4

=item * 读取 YAML 配置（复用 Eula::Utils::ReadWrite::read_yaml）

=item * 版本策略校验（C<version_policy>，支持跳转到对应脚本）

=item * 配置参数校验（C<check> 回调，配合 Eula::Check）

=item * 软件路径检查（C<soft>）

=item * 构建流程目录树（Eula::DIR）：shell / step / StepN / upload

=item * 生成 step 脚本、run 脚本、ALLSTEP.sh（全部提交命令的汇总）

=item * 输出 clean 脚本、备份旧 shell、（可选）写运行记录

=back

关键改进（相对旧版）：

=over 4

=item * B<显式命名>：step 名称由调用方传入，不再用 C<caller> /
C<sub_name> 反射推导。

=item * B<step 从 Step1 编号>：Step1..Step9 之后自然进入 Step10、Step11
（编号即内部计数器），起始编号可用 C<start_step> 配置。

=item * B<脚本统一带 shebang + set -e>：经 Eula::Script 写出。

=item * B<执行者为字符串>：每个层级的执行者就是一条命令前缀字符串
（如 C<'sh'>、C<'/opt/qsub -q all.q -l mf=20G'>），由流程编写者直接
给出；提交行统一为 C<{executor} {script} > {script}.log 2>&1>，
无需了解具体 qsub 参数。

=back

=head1 CONSTRUCTOR

=head2 new

    my $pipeline = Eula::Pipeline->new( \%opts );

构造流程对象。C<%opts> 说明：

=over 4

=item * C<conf_file> - B<必需>。YAML 配置文件路径。

=item * C<outdir> - 输出目录（默认 C<'.'>）。

=item * C<version_policy> - 版本策略哈希：
C<< { '1.0' => undef, '2.0' => '/path/script.pl' } >>。
C<undef> 表示支持该版本；脚本路径表示检测到该版本时用 C<$^X> 重新
调用该脚本并退出。未列出的版本会报错。

=item * C<check> - 配置校验回调：C<sub { my ($conf) = @_; ... }>。
约定 B<失败时 die>（典型用法是 C<< Eula::Check->check() >>）；
成功时正常返回即可，返回值不被当作错误指示。

=item * C<soft> - 软件路径哈希：C<< { perl => '/path/perl', ... } >>。
每个条目必须是非空文件（C<-s>），否则流程停止。

=item * C<clean> - clean 脚本输出方式：0=不输出；1=写本地；
2=写本地并复制到公共目录（默认 0）。

=item * C<clean_dir> / C<clean_deep_dir> - flag=2（复制到公共目录）时
B<必需>的公共目录，无默认值，必须由外部传入；缺失时会在
C<output_clean> 阶段报错。

=item * C<no_record> - 是否跳过运行记录（默认 0）。

=item * C<record_file> - 可选。统一流程调用日志文件路径。设置后每次
C<run> 以追加模式写入一条调用记录（时间 / 用户 / outdir / 命令行）；
B<未设置则不记录>（默认不写任何文件，也不会写入生成的流程目录）。

=item * C<verbose> - 打印配置（Data::Dumper，默认 0）。

=item * C<executor> - 默认执行者命令前缀（默认 C<'sh'>）。Step 级或
子步骤级未显式指定执行者时的最终默认。例如 C<'sh'>、
C<'/opt/qsub -q all.q -l mf=20G'>、C<'perl /path/run_all.pl'>。

=item * C<auto_pipe> - 预留的 autopipe 模式开关（默认 0）。当前仅保存该值，
流程逻辑中尚未使用；供后续需要区分执行模式的流程扩展。

=item * C<save_steps> - 是否把每个 run 脚本另存为
C<All_steps.{StepN}.sh>（默认 0）。

=item * C<start_step> - step 起始编号（默认 1，即 Step1 起；Step9
之后自然为 Step10、Step11...）。

=item * C<steps> - 可选。步骤 coderef 数组，等价于后续传给 C<run>。

=item * C<allow_empty_steps> - 是否允许空流程（默认 0）。为 1 时，即使没有任何
step，C<run> 也不报错，照常生成流程目录骨架（shell / shell/step / upload）与
空的 ALLSTEP.sh（仅 shebang + set -e）。默认 0：无 step 时直接报错，用于及早
暴露"步骤未注册"等编程错误。

=item * C<argv> - 可选。命令行参数数组引用（默认全局 C<@ARGV>）。
构造时即解析 C<options> 声明的自定义选项；剩余位置参数依次作为
C<conf_file> 与 C<outdir>（未显式给出时）。多余参数会报错；
C<@ARGV> 为空数组（无命令行参数）时自动打印用法帮助（C<usage>）
并报错退出。

=item * C<options> - 可选。声明流程自定义命令行选项，格式为
C<< { 'spec' => default, ... } >>。C<spec> 为 Getopt::Long 选项说明
（如 C<'sample=s'>、C<'threads|t=i'>、C<'force'>）；default 在选项
未给出时生效。解析结果通过 C<opt($name)> / C<options()> 获取。

=back

=head2 init

    $pipeline->init( \%opts );

初始化内部状态（由 C<new> 自动调用，一般无需直接使用）。

=head1 ACCESSORS

=over 4

=item * C<< $pipeline->conf() >> - 加载后的配置哈希（C<load_config> 之后）。

=item * C<< $pipeline->soft() >> - 软件路径哈希。

=item * C<< $pipeline->dirs() >> - Eula::DIR 目录树根节点。

=item * C<< $pipeline->clean() >> - Eula::Pipeline::Clean 对象。

=item * C<< $pipeline->upload() >> - Eula::Pipeline::Upload 对象。

=item * C<< $pipeline->path(@names) >> - 目录树路径快捷方式
（等价 C<< $pipeline->dirs->path(@names) >>）。

=item * C<< $pipeline->opt($name) >> - 获取流程自定义命令行选项的值
（由构造时 C<options> 声明）。

=item * C<< $pipeline->options() >> - 全部流程自定义选项的哈希引用。

=back

=head1 RUN

=head2 run

    my $ret = $pipeline->run( \&step1, \&step2, ... );

执行完整流程，顺序如下：

=over 4

=item 1. C<load_config>：读 YAML → 版本策略 → check 回调 → project_id
默认值 → 软检

=item 2. C<init_dirs>：创建 shell / shell/step 目录树

=item 3. C<init_upload>：创建 upload 节点与 Upload 对象

=item 4. C<init_clean>：创建 Clean 对象

=item 5. C<backup_shell>：把 shell 下已有脚本移到 C<shell_bak/时间戳>

=item 6. C<generate_allstep>：逐个调用步骤（把 pipeline 作为第一个参数），
生成 step / run / ALLSTEP.sh（全部提交命令的汇总，不另生成 All_steps.sh）

=item 7. C<output_clean>：按 C<clean> 选项输出 clean 脚本

=item 8. C<record>：若设置了 C<record_file>，以追加模式写入一条调用
记录（时间 / 用户 / outdir / 命令行）；未设置则跳过（默认不记录）

=back

返回 C<$self> 支持链式调用。每个步骤是 coderef，被调用时形如
C<< $step->($pipeline) >>，内部通过 C<< $p->add_step(...) >> 注册子任务。

=cut

=head1 COMMAND LINE

    perl some_pipeline.pl [options] <conf.yaml> [<outdir>]

命令行由构造时 C<options> 声明的选项与位置参数组成（详见 C<argv> /
C<options>），B<没有内置选项>，全部选项由流程开发者声明。

=head2 usage

    $pipeline->usage();           # 打印到 STDOUT
    $pipeline->usage(*STDERR);

打印用法帮助：C<perl $0 [声明选项] <conf.yaml> <outdir>>，选项占位由
C<options> 的 spec 自动生成（如 C<[--sample <value>]>）。当 C<@ARGV>
为空数组（无命令行参数）时自动调用后报错退出。

=head1 SCRIPT GENERATION

=head2 add_step

    my $cmd = $pipeline->add_step(
        name     => 'prepare',        # 必需：run 脚本名（显式命名）
        executor => 'sh',             # Step 级执行者：run 脚本的提交命令
        steps    => [
            {
                name     => 'make_dirs',     # 子脚本名（默认用序号）
                executor => '/opt/qsub -q all.q',  # 可选：覆盖该子脚本执行者
                commands => \&sub_make_dirs,  # coderef 或直接数组引用（可空）
                filename => undef,            # 可选：自定义脚本路径
            },
        ],
    );

在流程步骤中注册一个 step 并生成脚本：

=over 4

=item * step 目录：C<< shell/StepN >>（N 从 C<start_step> 递增）。

=item * 子脚本：C<< StepN/{q}.{name}.sh >>（q 从 1 递增），内容为
命令列表（经 Eula::Script 写出，带 shebang + set -e）。

=item * run 脚本：C<< shell/step/{project_id}_{StepN}_{name}.sh >>，
内容为该 step 下各子脚本的提交命令。

=item * C<executor>：Step 级执行者决定 run 脚本的提交命令（写入
ALLSTEP.sh）；子步骤级 C<executor> 决定每个 C<{q}.{name}.sh> 的
提交命令（写入 run 脚本）。子步骤未指定时继承 Step 级；Step 级未
指定时用 Pipeline 默认（C<new> 的 C<executor>，缺省 C<'sh'>）。

=item * 提交行格式统一为 C<< {executor} {script} > {script}.log 2>&1 >>。

=item * C<commands> - B<必需>。子步骤的命令：可以是 coderef（接收
pipeline 对象，可访问 C<< $p->conf / dirs / path / clean / upload >>，
返回命令数组或数组引用），也可以是直接数组引用。若结果为 B<空数组>，
该子步骤被跳过：不生成 shell 文件，也不报错；且 B<不消耗编号>
（q 仅在真正写出脚本时递增，后续子脚本编号不受影响）。

=item * 返回 run 脚本的提交命令，同时追加到 ALLSTEP 行列表
（C<run> 阶段统一写入 ALLSTEP.sh）。

=back

=cut

=head1 WORKED EXAMPLE: 从配置文件到完整流程目录

下面用一个完整的小流程演示 C<conf.yaml> + 脚本 → 生成的目录结构。

=head3 1. 配置文件 conf.yaml

    version : '1.0'
    project_id : DEMO_std_1
    species    : Homo_sapiens

    experiment_design :
        samples :
            sample_A : { dirs : /raw/sample_A }
            sample_B : { dirs : /raw/sample_B }

    Analysis :
        cluster : { resolution : 0.5 }

=head3 2. 流程脚本 run_demo.pl

    use strict; use warnings;
    use FindBin qw($Bin);
    use lib "$Bin/lib";
    use Eula::Pipeline;
    use Eula::Check;

    my $pipeline = Eula::Pipeline->new({
        conf_file      => 'conf.yaml',
        outdir         => 'out',
        version_policy => { '1.0' => undef },
        check          => sub {
            my ($conf) = @_;
            my $c = Eula::Check->new({ data => $conf, name => 'demo' });
            $c->require('project_id');
            $c->is_hash(['experiment_design', 'samples']);
            $c->check();          # 有错即 die
        },
        soft  => { perl => $^X },
        clean => 1,
    });

    $pipeline->run(\&run_prepare);

    sub run_prepare {
        my $p = shift;
        $p->add_step(
            name     => 'prepare',
            executor => 'sh',
            steps => [
                { name => 'make_dirs', commands => \&sub_make_dirs },
                { name => 'touch',     commands => \&sub_touch },
            ],
        );
    }

    sub sub_make_dirs {
        my $p = shift;
        $p->dirs->add('data', { mkdir => 1 });
        for my $s (sort keys %{$p->conf->{experiment_design}{samples}}) {
            $p->dirs->fd('data')->add($s, { mkdir => 1 });
        }
        return [ "echo '[demo] make dirs'" ];
    }

    sub sub_touch {
        my $p = shift;
        my @cmds;
        for my $s (sort keys %{$p->conf->{experiment_design}{samples}}) {
            my $f = $p->path('data', $s) . "/$s.counts.txt";
            push @cmds, "touch $f";
            $p->clean->add_clean($f);
        }
        return \@cmds;
    }

=head3 3. 生成的目录结构

    out/
    ├── shell/
    │   ├── Step1/
    │   │   ├── 1.make_dirs.sh          # #!/bin/bash + set -e + echo ...
    │   │   └── 2.touch.sh              # touch data/sample_A/counts.txt ...
    │   ├── step/
    │   │   └── DEMO_std_1_Step1_prepare.sh   # 两个子脚本的提交命令
    │   ├── ALLSTEP.sh                  # 全部 run 脚本提交命令的汇总
    │   └── DEMO_std_1.pipeout.clear.sh # rm -rf ...counts.txt
    ├── data/
    │   ├── sample_A/
    │   └── sample_B/
    ├── upload/                         # Upload 对象管理的目录

（调用日志不在流程目录内——如需记录，用 C<record_file> 指定统一日志文件）

=head3 4. 运行

    perl run_demo.pl
    bash out/shell/ALLSTEP.sh     # 依次执行所有 run 脚本

仓库中另有完整可运行示例：C<perl/example/pipeline/>（C<conf.yaml> +
C<example_pipeline.pl>）。

=cut

=head1 Eula::Pipeline::Clean

clean 脚本的累积与输出对象（与主包同文件）。

=head2 new

    my $clean = Eula::Pipeline::Clean->new({
        name   => 'DEMO_std_1',        # clean 文件名前缀
        public => {                    # flag=2 时必需的公共目录（无默认值）
            dir  => '/path/to/clear',
            deep => '/path/to/clear/deepclear',
        },
    });

=head2 add_clean / add_deepclean

    $clean->add_clean(@files);        # 记录 "rm -rf <file>"
    $clean->add_deepclean(@files);

=head2 output

    $clean->output( $outdir, $flag );

C<flag>：0=只打印到 STDOUT；1=写本地
（C<< <outdir>/<name>.pipeout.clear.sh >> 与 C<.deepclear.sh>）；
2=写本地并复制到公共目录。C<public> 目录（C<dir>/C<deep>）由 C<new>
传入，B<无默认值>；flag=2 时若缺失则直接报错，不会静默跳过。

=head1 Eula::Pipeline::Upload

upload 命令的累积对象（与主包同文件）。

=head2 new

    my $upload = Eula::Pipeline::Upload->new({ node => $dirs->fd('upload') });

初始化时记录 C<rm -rf upload/*> 与 C<mkdir -p upload> 两条命令。

=head2 path

    my $path = $upload->path();            # upload 目录路径
    my $path = $upload->path('report');    # 嵌套路径

=head2 add

    $upload->add( $cmd1, $cmd2, ... );     # 追加任意命令（如 ln -sf）

=head2 dump

    my @cmds = $upload->dump();            # 返回全部命令（列表）

=cut

=head1 INTERNAL METHODS

以下方法为内部实现，不建议外部调用：C<_parse_argv>、C<_option_usage>、
C<_spec_key>、C<_write_substep>、C<_sub_cmds>、C<_check_version>、
C<_check_soft>、C<_submit>。

=head1 SEE ALSO

L<Eula::DIR> - 流程目录树

L<Eula::Script> - 脚本文件写出（step/run/ALLSTEP 均经由它）

L<Eula::Check> - 配置校验（配合 C<check> 回调）

L<Eula::Utils::ReadWrite> - YAML 配置解析（C<read_yaml>）

