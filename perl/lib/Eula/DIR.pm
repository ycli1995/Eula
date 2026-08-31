package Eula::DIR;

use strict;
use warnings;

use Cwd qw/getcwd/;
use File::Basename qw/basename/;
use File::Path qw/make_path/;
use File::Spec;

use Eula::Utils::DEBUG qw/stop/;

our $Ordered = 0;
our $Verbose  = 1;
our $Mkdir = 1;
our $TraversalMethod = 'BFS';

my $StartFrom = 1;

sub new {
	my ($class, $opts) = @_;
	my $self = {};
	bless $self, $class;
	$self->init($opts);
	return $self;
}

sub init {
	my ($self, $opts) = @_;
	$opts //= {};

	# Either give an absolute <path>, or a <wkdir> + <name> pair.
	my $path;
	if (defined $opts->{path}) {
		$path = $opts->{path};
	} else {
		$opts->{wkdir} //= getcwd();
		$opts->{name}  //= '';
		$path = $opts->{name} =~ m{^/} ? $opts->{name}
		      : "$opts->{wkdir}/$opts->{name}";
	}

	$self->{_name} = basename($path);
	$self->{_path} = $path;
	$self->{_base} = $path;
	$self->{_tmp}  = $path;
	$self->{_parent} = undef;
	$self->{_child_names} = [];
	$self->{_child} = {};
	$self->{_index} = '';
	$self->{_next_index} = $StartFrom;
}

sub parent {
	my $self = shift;
	return $self->{_parent};
}

sub mkdir {
	my ($self, $opts) = @_;
	$opts //= {};

	$opts->{recursive} //= 0;

	make_path($self->{_path});
	return unless ($opts->{recursive});
	
	foreach (@{$self->{_child_names}}) {
		$self->{_child}->{$_}->mkdir({recursive => 1});
	}
}

sub add {
	my ($self, $names, $opts) = @_;
	$opts //= {};

	$opts->{ordered} //= $Ordered;
	$opts->{mkdir} //= $Mkdir;

	$names = [ $names ] unless (ref $names);
	stop('$names must be a ref for ARRAY.') unless (ref $names eq 'ARRAY');

	foreach (@{$names}) {
		next if (exists $self->{_child}->{$_});

		my $next_idx = '';
		if ($opts->{ordered}) {
			$next_idx = $self->_next_index() . ".";
			$self->{_next_index} += 1;
		}

		my $child = {
			_name => $_,
			_parent => $self,
			_base => $self->{_base},
			_tmp => $self->{_tmp},
			_child_names => [],
			_child => {},
			_index => $next_idx,
			_next_index => $StartFrom,
		};
		$child->{_path} = "$self->{_path}/$child->{_index}$child->{_name}";
		$child = bless $child, ref $self;

		$child->mkdir() if ($opts->{mkdir});

		$self->{_child}->{$_} = $child;
		push @{$self->{_child_names}}, $_;
	}
}

sub _next_index {
	my $self = shift;
	return $self->{_next_index};
}

sub get {
	my ($self, $name) = @_;
	return $self->{_child}->{$name};
}

sub children {
	my ($self) = @_;
	return map { $self->{_child}->{$_} } @{$self->{_child_names}};
}

sub child_names {
	my ($self) = @_;
	return @{$self->{_child_names}};
}

sub dump {
	my ($self) = @_;
	return join "\n", $self->_dump_lines();
}

sub _dump_lines {
	my ($self) = @_;

	my @lines = (sprintf qq{'%s' : '%s'}, $self->{_name}, $self->{_path});
	foreach my $child ($self->children()) {
		push @lines, $child->_dump_lines();
	}
	return @lines;
}

sub path {
	my ($self, @args) = @_;

	my $opts = (@args && ref($args[-1]) eq 'HASH') ? pop @args : {};
	my @names = @args;

	return $self->{_path} unless (@names);

	my $child = $self->fd(@names, $opts);
	return $child->{_path};
}

sub fd {
	my ($self, @args) = @_;

	my $opts = (@args && ref($args[-1]) eq 'HASH') ? pop @args : {};
	my @names = @args;

	my $current = $self;
	foreach my $name (@names) {
		$current = $current->_fd_one($name, $opts);
	}
	return $current;
}

sub _fd_one {
	my ($self, $name, $opts) = @_;

	return $self if ($name eq '.');

	if ($name eq '..') {
		my $parent = $self->{_parent};
		return $parent if (defined $parent);
		stop("No parent for searching '..'. This is the root DIR.");
	}

	$opts->{method} //= $TraversalMethod;

	my $child = undef;
	if ($opts->{method} eq 'BFS') {
		$child = $self->_fd_BFS($name);
	} else {
		$child = $self->_fd_DFS($name);
	}
	stop("'$name' is not found in DIR: $self->{_path}") unless (defined $child);
	return $child;
}

sub _fd_BFS {
	my ($self, $name, $queue) = @_;

	$queue //= [];
	my $out = undef;
	foreach (@{$self->{_child_names}}) {
		my $child = $self->{_child}->{$_};
		if ($_ eq $name) {
			$out = $child;
			last;
		}
		next unless (keys %{$child->{_child}});
		push @{$queue}, $child;
	}
	return $out if (defined $out);

	while (@{$queue}) {
		my $child = shift @{$queue};
		my $new_child = $child->_fd_BFS($name, $queue);
		return $new_child if (defined $new_child);
	}
	return $out
}

sub _fd_DFS {
	my ($self, $name) = @_;
	
	my $out = undef;
	foreach (@{$self->{_child_names}}) {
		$out = $self->{_child}->{$_};
		return $out if ($_ eq $name);
		
		$out = $out->_fd_DFS($name);
		return $out if (defined $out);
	}
	return $out;
}

# Relative path of this node against a base (default: the tree root path).
sub rel {
	my ($self, $base) = @_;
	$base //= $self->{_base};
	return File::Spec->abs2rel($self->{_path}, $base);
}

# Re-mount the whole tree under <newdir>, preserving the relative structure.
sub rebase {
	my ($self, $newdir) = @_;
	stop('Eula::DIR: rebase(newdir) must not be NULL.') if (!$newdir);

	my $old_base = $self->{_base};
	if (defined $self->{_parent}) {
		$self->{_path} = $newdir . "/" . $self->rel($old_base);
	} else {
		$self->{_path} = $newdir;
	}
	$self->{_base} = $newdir;

	foreach my $child ($self->children()) {
		$child->rebase($newdir);
	}
	return $self;
}

# Tmp path of this node. Optionally set a new tmp root, then return
# "<tmp_root>/<rel>" and create the directory when $Mkdir is on.
sub tmp {
	my ($self, $tmp) = @_;

	$self->{_tmp} = $tmp if ($tmp);

	my $path = $self->{_tmp} . "/" . $self->rel;
	make_path($path) if $Mkdir;

	return $path;
}

1;

__END__

=encoding utf8

=head1 NAME

Eula::DIR - 内存中的目录树抽象：构建、查找、路径计算

=head1 VERSION

Version 0.1

=head1 SYNOPSIS

    use Eula::DIR;

    # 构造：绝对路径，或 wkdir + name
    my $dirs = Eula::DIR->new({ path => '/data/proj' });

    # 构建目录树
    $dirs->add('shell', { mkdir => 1 });
    $dirs->fd('shell')->add('step', { mkdir => 1 });
    $dirs->fd('shell')->add([ 'Step1', 'Step2' ], { mkdir => 1 });

    # 查找与路径
    my $step = $dirs->fd('shell', 'step');      # 节点对象
    my $path = $dirs->path('shell', 'Step1');  # 路径字符串

    # 路径计算
    my $rel = $step->rel();                     # 相对树根的相对路径
    $dirs->rebase('/new/root');                 # 整树重挂到新根
    my $tmp = $step->tmp('/scratch');           # 临时目录路径

    # 调试输出
    print $dirs->dump();

=head1 DESCRIPTION

Eula::DIR 是一个内存中的目录树抽象，替代旧版 C<pipetools/DIR.pm>。

与旧版的关键差异：

=over 4

=item * B<无动态方法>：不使用 C<$dirs-E<gt>shell-E<gt>step> 这类运行时生成的
访问器，所有查找都通过显式的 C<get> / C<fd> / C<path> 完成。

=item * B<按名称去重的子节点哈希>：同一父节点下不允许重名（去重）。

=item * B<有序索引前缀>：C<add> 开启 C<ordered> 后子节点路径带 C<1.>、C<2.>
等前缀。

=item * B<递归查找>：C<fd> / C<path> 在子树内按 BFS（默认）或 DFS 查找，
支持多级链式 C<fd('a','b','c')>。

=item * B<路径计算>：C<rel>（相对路径）、C<rebase>（整树重挂）、C<tmp>
（临时目录映射）。

=item * B<无 shell 反引号>：目录创建使用 C<File::Path::make_path>。

=back

每个节点（包括根）内部保存 C<_name>、C<_path>、C<_parent>、C<_base>、
C<_tmp> 等字段；子节点按插入顺序记录在 C<_child_names>，并通过
C<_child> 哈希按名称索引。C<_base> 默认为树根路径（C<rel> 的默认基准），
C<_tmp> 默认为节点自身路径（C<tmp> 的默认基准）。

=head1 PACKAGE VARIABLES

以下包级变量作为 C<add> 等方法未显式传参时的默认值，可通过
C<local $Eula::DIR::Mkdir = 0> 等方式临时覆盖。

=over 4

=item * C<$Eula::DIR::Ordered> - C<add> 的默认 C<ordered> 开关（默认 0）。

=item * C<$Eula::DIR::Mkdir> - C<add> 的默认 C<mkdir> 开关，同时控制
C<tmp> 是否自动建目录（默认 1）。

=item * C<$Eula::DIR::TraversalMethod> - C<fd> / C<path> 的默认遍历方式，
C<'BFS'> 或 C<'DFS'>（默认 C<'BFS'>）。

=item * C<$Eula::DIR::Verbose> - 保留字段，当前未使用。

=back

=cut

=head1 CONSTRUCTOR

=head2 new

    my $dirs = Eula::DIR->new( \%opts );

构造一棵新目录树并返回根节点。构造时不会在磁盘上创建任何目录
（目录由 C<add> 的 C<mkdir> 选项或 C<mkdir> 方法创建）。

支持两种路径指定方式（二选一）：

=over 4

=item * C<path> - 直接给定目录的绝对路径。

=item * C<wkdir> + C<name> - 由 C<"$wkdir/$name"> 组成路径；
C<wkdir> 默认当前工作目录，C<name> 默认空。若 C<name> 本身是绝对路径，
则直接使用 C<name>。

=back

示例：

    my $a = Eula::DIR->new({ path => '/tmp/out' });
    my $b = Eula::DIR->new({ wkdir => '/tmp', name => 'out' });   # 同上
    my $c = Eula::DIR->new();                                      # 当前目录

=head2 init

    $dirs->init( \%opts );

初始化节点内部状态（由 C<new> 自动调用，一般无需直接使用）。

=cut

=head1 TREE CONSTRUCTION

=head2 add

    $dirs->add( $names, \%opts );

为当前节点添加子节点。C<$names> 可以是单个名字或数组引用；
C<%opts> 支持：

=over 4

=item * C<ordered> - 是否给子节点加序号前缀（C<1.>、C<2.>...），
默认取 C<$Eula::DIR::Ordered>。

=item * C<mkdir> - 是否同时创建磁盘目录，默认取 C<$Eula::DIR::Mkdir>。

=back

行为说明：

=over 4

=item * 同名子节点已存在时跳过（去重），不重复添加。

=item * 子节点通过 C<get> / C<fd> / C<path> 访问；C<add> 的返回值不
应依赖。

=item * 子节点继承父节点的 C<_base> 与 C<_tmp>。

=back

示例：

    $dirs->add('shell', { mkdir => 1 });          # 单个
    $dirs->add([ 'a', 'b', 'c' ], { mkdir => 0 });# 批量
    $dirs->add('step', { ordered => 1, mkdir => 1 });  # 路径变为 .../1.step

=head2 mkdir

    $dirs->mkdir( \%opts );

创建当前节点对应的磁盘目录（含父目录，等价 C<mkdir -p>）。
C<mkdir({ recursive => 1 })> 会递归创建所有子孙节点的目录。

=head2 parent

    my $parent = $dirs->parent();

返回父节点对象；根节点返回 C<undef>。

=head2 get

    my $child = $dirs->get( $name );

按名字返回 B<直接子节点> 对象；不存在时返回 C<undef>。
如需在子树内递归查找，使用 C<fd>。

=head2 children

    my @children = $dirs->children();

返回所有直接子节点对象（按插入顺序）；标量上下文返回数量。

=head2 child_names

    my @names = $dirs->child_names();

返回所有直接子节点的名字（按插入顺序）。

=cut

=head1 LOOKUP

=head2 path

    my $path = $dirs->path();               # 自身路径
    my $path = $dirs->path('a');            # 子节点路径
    my $path = $dirs->path('a', 'b');       # 多级链式
    my $path = $dirs->path('x', { method => 'DFS' });

返回节点的完整路径字符串。传入名字时等价于
C<< $dirs->fd(@names)->{_path} >>，且在子树内递归查找
（不要求是直接子节点）。

=head2 fd

    my $node = $dirs->fd( @names, \%opts );

在子树内按名字查找并返回节点对象，支持多级链式
（C<fd('a','b')> 等价于先找 C<'a'> 再在其子树内找 C<'b'>）。
特殊名：C<'.'> 返回自身，C<'..'> 返回父节点。

C<%opts> 支持：

=over 4

=item * C<method> - C<'BFS'> 或 C<'DFS'>，默认取
C<$Eula::DIR::TraversalMethod>。

=back

同名节点存在多个时返回第一个匹配（遍历顺序决定）。未找到时
C<stop> 报错。C<fd()> 无参调用返回自身。

=cut

=head1 PATH UTILITIES

=head2 rel

    my $rel = $node->rel();             # 相对树根
    my $rel = $node->rel($base);        # 相对指定基准

返回当前节点相对基准的路径（C<File::Spec::abs2rel>）。默认基准为
树根路径（C<_base>）。

=head2 rebase

    my $ret = $dirs->rebase( $newdir );

将整棵树递归重挂到 C<$newdir> 下，保持相对结构不变；同步更新所有
节点的 C<_path> 与 C<_base>。返回 C<$self> 支持链式调用。
常用于在生成树后以新的根目录重建路径。

=head2 tmp

    my $path = $node->tmp();            # 默认：<_tmp>/<rel>
    my $path = $node->tmp('/scratch');  # 同时设置新的 tmp 根

返回临时目录路径（C<< <_tmp> . "/" . rel >>），并在
C<$Eula::DIR::Mkdir> 开启时自动创建该目录。传入参数时先更新节点的
C<_tmp>。

=cut

=head1 DEBUGGING

=head2 dump

    my $text = $dirs->dump();

递归生成目录树的文本描述，每行格式为 C<'name' : '/path'>，
可用于调试。返回字符串（不含结尾换行）。

=cut

=head1 INTERNAL METHODS

以下下划线开头的方法为内部实现，不建议外部调用：

=over 4

=item * C<_next_index> - 有序索引计数。

=item * C<_dump_lines> - C<dump> 的递归实现。

=item * C<_fd_one> - 单级查找（含 C<.> / C<..> 语义）。

=item * C<_fd_BFS> / C<_fd_DFS> - BFS / DFS 子树遍历。

=back

=head1 SEE ALSO

L<Eula::Pipeline> - 基于 Eula::DIR 构建流程目录并生成脚本的编排层

L<Eula::Script> - 脚本文件写出

L<Eula::Check> - 配置参数校验

