package Eula::Check;

use strict;
use warnings;

use Scalar::Util qw/looks_like_number/;
use Term::ANSIColor qw(:constants);

use Eula::Utils::DEBUG qw/check_ref stop/;

our $Version = '0.1';

sub new {
	my ($class, $opts) = @_;
	my $self = bless {}, $class;
	$self->init($opts);
	return $self;
}

sub init {
	my ($self, $opts) = @_;
	$opts //= {};

	my $data = $opts->{data};
	check_ref($data, 'HASH');

	$self->{_data}     = $data;
	$self->{_base_dir} = $opts->{base_dir};
	$self->{_name}     = $opts->{name} // 'Eula::Check';
	$self->{_color}    = $opts->{color} // 1;
	$self->{_errors}   = [];
	return $self;
}

##########################
###### Path helpers ######
##########################

# <path> is either a scalar (single top-level key) or an arrayref (nested path).
# NOTE: dotted strings like "a.b" are NOT split, because real config keys
# may themselves contain dots (e.g. "is.doubletfinder").
sub _norm_path {
	my ($self, $path) = @_;
	return ($path) if (!ref $path);
	return @{$path} if (ref $path eq 'ARRAY');
	stop('Eula::Check: <path> must be a string or an arrayref.');
}

sub _find {
	my ($self, @path) = @_;

	my $data = $self->{_data};
	return (0, undef) unless (ref($data) eq 'HASH');

	foreach my $key (@path) {
		return (0, undef) unless (ref($data) eq 'HASH' && exists $data->{$key});
		$data = $data->{$key};
	}
	return (1, $data);
}

# Values that are present and defined; used by "soft" value checks,
# which are skipped when the parameter is absent or NULL.
sub _soft_value {
	my ($self, $path) = @_;
	my @path = $self->_norm_path($path);
	my ($found, $value) = $self->_find(@path);
	return (0, undef) unless ($found && defined $value);
	return (1, $value);
}

# For path checks (file/dir/path_exists): an arrayref value means
# "check each element", otherwise check the single scalar.
sub _path_values {
	my ($self, $path) = @_;
	my @path = $self->_norm_path($path);
	my ($found, $value) = $self->_find(@path);
	return () unless ($found && defined $value);
	return @{$value} if (ref($value) eq 'ARRAY');
	return ($value);
}

sub _path_str {
	my ($self, $path) = @_;
	my @path = $self->_norm_path($path);
	return join '.', @path;
}

sub _abs {
	my ($self, $value) = @_;
	return $value if ($value =~ m{^/});
	return "$self->{_base_dir}/$value" if ($self->{_base_dir});
	return $value;
}

sub _error {
	my ($self, $msg) = @_;
	push @{$self->{_errors}}, "[$self->{_name}] $msg";
}

##########################
####### Reporting ########
##########################

sub errors {
	my ($self) = @_;
	return $self->{_errors};
}

sub message {
	my ($self) = @_;
	return join "\n", @{$self->{_errors}};
}

sub is_ok {
	my ($self) = @_;
	return !@{$self->{_errors}};
}

# Print collected errors (optionally colored) and return the error count.
sub print_errors {
	my ($self, $fh) = @_;
	$fh //= *STDOUT;

	my $n = @{$self->{_errors}};
	return 0 unless $n;

	my ($red, $reset) = $self->{_color} ? (RED, RESET) : ('', '');
	foreach my $err (@{$self->{_errors}}) {
		print $fh $red, '[Error] ', $reset, "$err\n";
	}
	return $n;
}

# Finalize: return collected errors if clean.
# On failure, print errors to STDERR and die with a concise message
# (pass {stack => 1} to keep the full stack trace instead).
sub check {
	my ($self, $opts) = @_;
	$opts //= {};
	return $self->{_errors} if $self->is_ok;

	stop($self->message) if $opts->{stack};

	$self->print_errors(*STDERR);
	die "ERROR: [$self->{_name}] config check failed.\n";
}

##########################
###### Presence ##########
##########################

# Enforce that the parameter exists, is defined, and (for scalars) is non-empty.
# With {can_be_null => 1}: the key must exist, but its value may be NULL/empty.
sub require {
	my ($self, $path, $opts) = @_;
	$opts //= {};

	my $path_str = $self->_path_str($path);
	my @path = $self->_norm_path($path);

	my ($found, $value) = $self->_find(@path);
	if (!$found) {
		$self->_error("<$path_str> is missing.");
		return 0;
	}
	return 1 if ($opts->{can_be_null});
	if (!defined $value) {
		$self->_error("<$path_str> is NULL.");
		return 0;
	}
	if (!ref($value) && $value eq '') {
		$self->_error("<$path_str> is empty.");
		return 0;
	}
	return 1;
}

# Batch presence check over multiple top-level keys.
# Returns the number of failed keys.
sub require_all {
	my ($self, $keys, $opts) = @_;
	check_ref($keys, 'ARRAY');
	$opts //= {};

	my $fail = 0;
	foreach my $key (@{$keys}) {
		$fail++ unless $self->require($key, $opts);
	}
	return $fail;
}

sub nonempty {
	my ($self, $path) = @_;
	my ($found, $value) = $self->_soft_value($path);
	return 1 unless $found;
	my $path_str = $self->_path_str($path);

	if (ref($value) eq 'ARRAY' && @{$value}) { return 1; }
	if (ref($value) eq 'HASH'  && keys %{$value}) { return 1; }
	if (!ref($value) && $value ne '') { return 1; }

	$self->_error("<$path_str> must be non-empty.");
	return 0;
}

##########################
####### Value type #######
##########################

sub is_scalar {
	my ($self, $path) = @_;
	my ($found, $value) = $self->_soft_value($path);
	return 1 unless $found;
	my $path_str = $self->_path_str($path);

	if (ref $value) {
		$self->_error("<$path_str> must be a scalar, got " . ref($value) . ".");
		return 0;
	}
	return 1;
}

sub is_number {
	my ($self, $path) = @_;
	my ($found, $value) = $self->_soft_value($path);
	return 1 unless $found;
	my $path_str = $self->_path_str($path);

	return 1 if (looks_like_number($value));
	$self->_error("<$path_str> = '$value' is not a number.");
	return 0;
}

sub is_int {
	my ($self, $path) = @_;
	my ($found, $value) = $self->_soft_value($path);
	return 1 unless $found;
	my $path_str = $self->_path_str($path);

	return 1 if (looks_like_number($value) && $value == int($value));
	$self->_error("<$path_str> = '$value' is not an integer.");
	return 0;
}

sub is_bool {
	my ($self, $path) = @_;
	my ($found, $value) = $self->_soft_value($path);
	return 1 unless $found;
	my $path_str = $self->_path_str($path);

	return 1 if (looks_like_number($value) && ($value == 0 || $value == 1));
	return 1 if ($value =~ /^(?:true|false|yes|no)$/i);
	$self->_error("<$path_str> = '$value' is not a boolean.");
	return 0;
}

sub is_array {
	my ($self, $path) = @_;
	my ($found, $value) = $self->_soft_value($path);
	return 1 unless $found;
	my $path_str = $self->_path_str($path);

	return 1 if (ref($value) eq 'ARRAY');
	$self->_error("<$path_str> must be an array, got "
		. (ref($value) || 'a scalar') . ".");
	return 0;
}

sub is_hash {
	my ($self, $path) = @_;
	my ($found, $value) = $self->_soft_value($path);
	return 1 unless $found;
	my $path_str = $self->_path_str($path);

	return 1 if (ref($value) eq 'HASH');
	$self->_error("<$path_str> must be a hash, got "
		. (ref($value) || 'a scalar') . ".");
	return 0;
}

##########################
####### Constraints ######
##########################

sub enum {
	my ($self, $path, $allowed) = @_;
	check_ref($allowed, 'ARRAY');

	my ($found, $value) = $self->_soft_value($path);
	return 1 unless $found;
	my $path_str = $self->_path_str($path);

	return 1 if (grep { $_ eq $value } @{$allowed});
	$self->_error("<$path_str> = '$value' is not allowed; "
		. "must be one of: " . join(', ', @{$allowed}) . ".");
	return 0;
}

# Numeric range check. <limits> supports gt / ge / lt / le (any subset).
sub range {
	my ($self, $path, $limits) = @_;
	check_ref($limits, 'HASH');

	my ($found, $value) = $self->_soft_value($path);
	return 1 unless $found;
	my $path_str = $self->_path_str($path);

	if (!looks_like_number($value)) {
		$self->_error("<$path_str> = '$value' is not a number.");
		return 0;
	}

	my $ok = 1;
	foreach my $op (qw/gt ge lt le/) {
		next unless (defined $limits->{$op});
		my $sym  = { gt => '>', ge => '>=', lt => '<', le => '<=' }->{$op};
		my $pass = $op eq 'gt' ? $value >  $limits->{$op}
		         : $op eq 'ge' ? $value >= $limits->{$op}
		         : $op eq 'lt' ? $value <  $limits->{$op}
		         :               $value <= $limits->{$op};
		unless ($pass) {
			$self->_error("<$path_str> = '$value' must satisfy $sym $limits->{$op}.");
			$ok = 0;
		}
	}
	return $ok;
}

##########################
###### Path checks #######
##########################

sub file {
	my ($self, $path, $opts) = @_;
	$opts //= {};

	my $path_str = $self->_path_str($path);

	my $ok = 1;
	foreach my $value ($self->_path_values($path)) {
		my $abs = $self->_abs($value);
		next if (-f $abs && (!$opts->{size} || -s $abs));
		$self->_error("<$path_str> is not an existing file"
			. ($opts->{size} ? ' (non-empty)' : '') . ": $abs");
		$ok = 0;
	}
	return $ok;
}

sub dir {
	my ($self, $path) = @_;

	my $path_str = $self->_path_str($path);

	my $ok = 1;
	foreach my $value ($self->_path_values($path)) {
		my $abs = $self->_abs($value);
		next if (-d $abs);
		$self->_error("<$path_str> is not an existing directory: $abs");
		$ok = 0;
	}
	return $ok;
}

sub path_exists {
	my ($self, $path) = @_;

	my $path_str = $self->_path_str($path);

	my $ok = 1;
	foreach my $value ($self->_path_values($path)) {
		my $abs = $self->_abs($value);
		next if (-e $abs);
		$self->_error("<$path_str> does not exist: $abs");
		$ok = 0;
	}
	return $ok;
}

1;

__END__

=encoding utf8

=head1 NAME

Eula::Check - 配置参数的命令式校验器

=head1 VERSION

Version 0.1

=head1 SYNOPSIS

    use Eula::Check;

    my $conf = read_yaml($conf_file);   # 先解析配置（Eula::Utils::ReadWrite）

    my $check = Eula::Check->new({
        data     => $conf,                      # 已解析的配置哈希
        base_dir => dirname($conf_file),        # 相对路径的解析基准
        name     => 'demo',                     # 错误信息前缀
    });

    # 必填项
    $check->require('project_id');
    $check->require(['experiment_design', 'samples']);

    # 值类型 / 取值约束
    $check->is_hash(['experiment_design', 'samples']);
    $check->range(['Analysis', 'cluster', 'resolution'], { gt => 0 });
    $check->enum(['Analysis', 'integration', 'method'], [ 'harmony', 'CCA' ]);

    # 文件 / 目录存在性
    $check->dir(['experiment_design', 'ref']);

    # 收尾：有错即抛（打印到 STDERR 后 die），无错返回
    $check->check();

=head1 DESCRIPTION

Eula::Check 用于对已解析的配置哈希做逐参数校验，替代旧版
C<pipetools> 中手写的 C<check_conf> / C<check_tag> 样板代码。

设计要点：

=over 4

=item * B<命令式>：针对具体参数逐个调用校验方法，不引入声明式 schema
（不同分析需求的配置组织形式各异）。

=item * B<两条规则>：

    =over 4

    =item 1. C<require>（及 C<require_all>）负责"必须存在/非空"。

    =item 2. 其余取值校验（C<is_*>、C<enum>、C<range>、C<file>、C<dir> 等）
    是"软校验"：参数缺失或为 NULL 时自动跳过，不报错。

    =back

=item * B<错误收集>：校验错误累积在内部，不"首错即死"；由调用方决定
用 C<check()> 统一抛错，还是取 C<errors()> 自行处理。

=item * B<路径约定>：C<$path> 为顶层键时传标量字符串
（如 C<'project_id'>）；嵌套路径传数组引用（如
C<['experiment_design','samples']>）。B<不支持点号字符串拆分>，因为
真实键名可能本身含点（如 C<'is.doubletfinder'>）。

=back

=head1 CONSTRUCTOR

=head2 new

    my $check = Eula::Check->new( \%opts );

构造校验器。C<%opts>：

=over 4

=item * C<data> - B<必需>。已解析的配置哈希引用。

=item * C<base_dir> - 可选。文件/目录校验中相对路径的解析基准
（常用于传配置文件所在目录，使 C<genes/mt_list.xls> 这类相对路径
能正确解析）。

=item * C<name> - 可选。错误信息前缀（默认 C<'Eula::Check'>）。

=item * C<color> - 可选。C<print_errors> 是否输出 ANSI 颜色
（默认 1）。

=back

=head2 init

    $check->init( \%opts );

初始化内部状态（由 C<new> 自动调用，一般无需直接使用）。

=cut

=head1 REPORTING

=head2 errors

    my $errors = $check->errors();

返回已收集的错误数组引用（每条为字符串，形如
C<[name] <path> is missing.>）。

=head2 message

    my $text = $check->message();

返回所有错误合并后的字符串（以换行分隔）；无错误时为空串。

=head2 is_ok

    my $ok = $check->is_ok();

无任何错误时返回真值。

=head2 print_errors

    my $count = $check->print_errors();          # 默认打印到 STDOUT
    my $count = $check->print_errors(*STDERR);   # 指定文件句柄

把收集的错误以 C<[Error]> 前缀打印（C<color> 开启时为红色），返回错误
条数。无错误时返回 0 且不输出。

=head2 check

    $check->check();              # 有错即 die
    $check->check({ stack => 1 });# 需要时保留完整堆栈

收尾方法：无错误时返回错误数组引用（空数组）；有错误时默认把错误打印
到 STDERR 后以简洁消息 die（无堆栈）。传 C<< { stack => 1 } >> 时改用
C<stop>（带完整堆栈）。

=cut

=head1 PRESENCE

=head2 require

    my $ok = $check->require( $path );
    my $ok = $check->require( $path, { can_be_null => 1 } );

强制参数必须存在。默认要求值已定义且（对标量）非空串：
缺失 / NULL / 空串均报错。

C<< { can_be_null => 1 } >> 时只要求键存在，值允许为 NULL 或空串。

=head2 require_all

    my $fail = $check->require_all( \@keys, \%opts );

批量检查多个顶层键（C<%opts> 原样透传给 C<require>，如
C<< { can_be_null => 1 } >>）。返回失败的键数量。

=head2 nonempty

    my $ok = $check->nonempty( $path );

值必须非空：标量非空串、数组非空、哈希非空。参数缺失/NULL 时跳过。

=cut

=head1 VALUE TYPE

以下方法均为"软校验"：参数缺失或为 NULL 时直接通过。

=head2 is_scalar

    $check->is_scalar( $path );

值必须是非引用的标量。

=head2 is_number

    $check->is_number( $path );

值必须是数字（C<Scalar::Util::looks_like_number>）。

=head2 is_int

    $check->is_int( $path );

值必须是整数。

=head2 is_bool

    $check->is_bool( $path );

值必须是布尔：C<0>/C<1>，或大小写不敏感的 C<true>/C<false>/C<yes>/C<no>
（覆盖 YAML 中 C<TRUE>/C<FALSE> 被解析为 0/1 以及带引号的字符串两种情况）。

=head2 is_array

    $check->is_array( $path );

值必须是数组引用。

=head2 is_hash

    $check->is_hash( $path );

值必须是哈希引用。

=cut

=head1 CONSTRAINTS

=head2 enum

    my $ok = $check->enum( $path, \@allowed );

值必须属于白名单 C<\@allowed>（字符串精确匹配）。参数缺失/NULL 时跳过。

=head2 range

    my $ok = $check->range( $path, \%limits );

数值范围检查。C<%limits> 支持 C<gt> / C<ge> / C<lt> / C<le>
（可任意组合）。值非数字时报错。

示例：

    $check->range(['Analysis', 'cluster', 'resolution'], { gt => 0, le => 1 });

=cut

=head1 PATH CHECKS

以下方法检查配置中的路径（文件/目录）是否存在。相对路径经 C<base_dir>
解析；数组值（如 C<dirs : [a, b]>）会逐项检查。参数缺失/NULL 时跳过。

=head2 file

    my $ok = $check->file( $path );
    my $ok = $check->file( $path, { size => 1 } );   # 额外要求非空文件

值必须是已存在的普通文件（C<-f>）。C<size> 开启时要求文件非空（C<-s>）。

=head2 dir

    my $ok = $check->dir( $path );

值必须是已存在的目录（C<-d>）。

=head2 path_exists

    my $ok = $check->path_exists( $path );

值必须是已存在的文件或目录（C<-e>）。

=cut

=head1 INTERNAL METHODS

以下下划线开头的方法为内部实现，不建议外部调用：
C<_norm_path>、C<_find>、C<_soft_value>、C<_path_values>、C<_path_str>、
C<_abs>、C<_error>。

=head1 SEE ALSO

L<Eula::Pipeline> - 编排层（其 C<check> 回调配合本模块使用）

L<Eula::Utils::ReadWrite> - 配置解析（C<read_yaml>）

L<Eula::DIR> - 目录树抽象

