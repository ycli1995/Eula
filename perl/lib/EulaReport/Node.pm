package EulaReport::Node;

use strict;
use warnings;

use Eula::Utils::DEBUG qw(stop);

#===============================================================================
#  EulaReport::Node — 报告节点树基类
#
#  所有报告节点均继承此类。节点分为两类：
#    容器节点 (is_leaf => 0)：可包含子节点，如 Section, Menu, TabGroup
#    叶子节点 (is_leaf => 1)：不可包含子节点，如 Image, Table, Description
#
#  每个节点携带一个 {data} 哈希用于存储类型相关的属性，以及一个
#  {children} 数组用于存储子节点。
#
#  未来由 Numbering 阶段注入的元数据（如 number）也存储在 {data} 中。
#===============================================================================

#---------------------------------------------------------------------------
#  Constructor
#     EulaReport::Node::XXX->new(key => value, ...)
#
#  子类需重写 new() 以校验必需字段并通过该类设置 _leaf 标记。
#---------------------------------------------------------------------------
sub new {
    my ($class, %data) = @_;

    my $self = {
        children => [],
        data     => {%data},
        _leaf    => 0,   # 默认容器；叶子子类在 SUPER::new 之后覆盖为 1
    };
    bless $self, $class;

    return $self;
}

#---------------------------------------------------------------------------
#  add_child($child_node) → $child_node
#
#  将子节点添加到当前节点，返回子节点以便链式调用。
#  叶子节点调用此方法将抛出异常。
#---------------------------------------------------------------------------
sub add_child {
    my ($self, $child) = @_;

    stop(ref($self), " is a leaf node, cannot add child") if $self->is_leaf;

    push @{$self->{children}}, $child;
    return $child;
}

#---------------------------------------------------------------------------
#  _add_child_class($module, $class, @args) → $child_node
#
#  所有 add_* 便捷方法的统一实现：
#    1. require $module — 延迟加载目标类所在模块，保证单独 use
#       某节点模块（如 EulaReport::Node::Menu）时其 add_* 方法仍可用；
#    2. $class->new(@args) — 构造目标节点；
#    3. add_child — 加入子节点并返回（支持链式调用）。
#---------------------------------------------------------------------------
sub _add_child_class {
    my ($self, $module, $class, @args) = @_;

    # 注意：变量形式的 require 将字符串视为文件名而非模块名，
    # 因此需手动把 "::" 转换为路径分隔符。
    (my $file = "$module.pm") =~ s{::}{/}g;
    require $file;

    return $self->add_child($class->new(@args));
}

#---------------------------------------------------------------------------
#  children() → @children
#
#  返回所有子节点列表。
#---------------------------------------------------------------------------
sub children {
    my $self = shift;
    return @{$self->{children}};
}

#---------------------------------------------------------------------------
#  has_children() → $bool
#---------------------------------------------------------------------------
sub has_children {
    my $self = shift;
    return scalar @{$self->{children}} > 0;
}

#---------------------------------------------------------------------------
#  child_count() → $int
#---------------------------------------------------------------------------
sub child_count {
    my $self = shift;
    return scalar @{$self->{children}};
}

#---------------------------------------------------------------------------
#  is_leaf() → $bool
#---------------------------------------------------------------------------
sub is_leaf {
    my $self = shift;
    return $self->{_leaf};
}

#---------------------------------------------------------------------------
#  type() → $string
#
#  返回节点类型的小写名称（即类名去掉 EulaReport::Node:: 前缀）。
#  例如 EulaReport::Node::Image → "image"
#---------------------------------------------------------------------------
sub type {
    my $self = shift;
    (my $type = ref($self)) =~ s/^EulaReport::Node:://;
    return lc($type);
}

#---------------------------------------------------------------------------
#  get($key) → $value
#
#  从节点数据哈希中读取属性值。
#---------------------------------------------------------------------------
sub get {
    my ($self, $key) = @_;
    return $self->{data}->{$key};
}

#---------------------------------------------------------------------------
#  set($key, $value) → $self
#
#  向节点数据哈希中写入属性值，返回自身以便链式调用。
#---------------------------------------------------------------------------
sub set {
    my ($self, $key, $value) = @_;
    $self->{data}->{$key} = $value;
    return $self;
}

#---------------------------------------------------------------------------
#  data_hash() → \%data
#
#  返回节点数据哈希的引用。
#---------------------------------------------------------------------------
sub data_hash {
    my $self = shift;
    return $self->{data};
}

#---------------------------------------------------------------------------
#  _require_fields($node_data_hashref, @required_keys)
#
#  内部辅助方法：校验必需字段是否存在且已定义。
#---------------------------------------------------------------------------
sub _require_fields {
    my ($class, $data, @keys) = @_;

    foreach my $k (@keys) {
        stop("-$k is required for ", (ref($class) || $class))
            unless exists $data->{$k} && defined $data->{$k};
    }
}

1;

__END__

=encoding utf8

=head1 NAME

EulaReport::Node — 报告节点树基类

=head1 SYNOPSIS

    use EulaReport::Node::Section;
    use EulaReport::Node::Menu;
    use EulaReport::Node::Image;

    my $section = EulaReport::Node::Section->new(id => "intro");
    $section->add_child(
        EulaReport::Node::Menu->new(title => "概述")
    )->add_child(
        EulaReport::Node::Image->new(
            file    => "plot.png",
            caption => "示例图",
        )
    );

=head1 DESCRIPTION

EulaReport::Node 定义了报告节点树的基类。所有节点类型（Section, Menu, Image 等）
均继承此类。节点之间的父子关系通过 add_child() 构建，形成一棵类型化树。

这棵树将被后续模块消费：
- L<EulaReport::Numbering> 遍历树注入编号
- L<EulaReport::Renderer::HTML> 遍历树生成 HTML

=head1 NODE TYPES

    容器节点（可包含子节点）：
        Section, Menu, SubMenu, SSubMenu, NextMenu, TabGroup

    叶子节点（不可包含子节点）：
        Image, ImagePair, ImageGrid, ImagePairGrid, ImageMatrix,
        Table, TableGroup, Description, FileList,
        PlotGrid, PageBreak

=head1 METHODS

=over 4

=item B<new(%data)>

构造节点实例。子类应重写此方法进行字段校验。

=item B<add_child($child_node)>

添加子节点，返回子节点以支持链式调用。叶子节点调用将抛出异常。

=item B<children()>

返回所有子节点列表。

=item B<has_children()> / B<child_count()>

子节点状态查询：是否有子节点 / 子节点数量。

=item B<is_leaf()>

是否为叶子节点。

=item B<type()>

返回节点类型的小写名称。

=item B<get($key)>

读取节点数据属性。

=item B<set($key, $value)>

写入节点数据属性，返回自身。

=item B<data_hash()>

以哈希引用形式返回节点数据。

=back
