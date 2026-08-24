package EulaReport::Node::TabGroup;

use strict;
use warnings;

use parent 'EulaReport::Node';

use Eula::Utils::DEBUG qw(stop);

#===============================================================================
#  EulaReport::Node::TabGroup — 任意内容标签页组（容器节点）
#
#  对应 old: any2vertab, any2hontab, any2child_vtab
#
#  TabGroup 是一个容器节点：其 children 是每个标签页的内容。
#  标签页的名称通过 -names 数组指定，顺序与 children 一一对应。
#
#  Required: -names (ARRAY ref)
#  Optional:  -orientation (default 'vertical', 可选 'horizontal', 'child_vertical')
#             -caption, -note, -help, -class, -id
#===============================================================================

sub new {
    my ($class, %data) = @_;

    $class->_require_fields(\%data, qw(names));
    stop("-names must be ARRAY ref") unless ref $data{names} eq 'ARRAY';

    $data{orientation} //= 'vertical';
    $data{caption}     //= '';
    $data{note}        //= '';
    $data{help}        //= undef;
    $data{class}       //= undef;
    $data{id}          //= undef;

    my $self = $class->SUPER::new(%data);
    $self->{_leaf} = 0;
    return $self;
}

#===============================================================================
#  Convenience — TabGroup 接受所有类型子节点
#===============================================================================

sub add_menu {
    return shift->_add_child_class('EulaReport::Node::Menu', 'EulaReport::Node::Menu', @_);
}

sub add_submenu {
    return shift->_add_child_class('EulaReport::Node::Menu', 'EulaReport::Node::SubMenu', @_);
}

sub add_ssubmenu {
    return shift->_add_child_class('EulaReport::Node::Menu', 'EulaReport::Node::SSubMenu', @_);
}

sub add_next_menu {
    return shift->_add_child_class('EulaReport::Node::Menu', 'EulaReport::Node::NextMenu', @_);
}

sub add_image {
    return shift->_add_child_class('EulaReport::Node::Image', 'EulaReport::Node::Image', @_);
}

sub add_image_pair {
    return shift->_add_child_class('EulaReport::Node::Image', 'EulaReport::Node::ImagePair', @_);
}

sub add_image_grid {
    return shift->_add_child_class('EulaReport::Node::Image', 'EulaReport::Node::ImageGrid', @_);
}

sub add_image_pair_grid {
    return shift->_add_child_class('EulaReport::Node::Image', 'EulaReport::Node::ImagePairGrid', @_);
}

sub add_image_matrix {
    return shift->_add_child_class('EulaReport::Node::Image', 'EulaReport::Node::ImageMatrix', @_);
}

sub add_plot_grid {
    return shift->_add_child_class('EulaReport::Node::Image', 'EulaReport::Node::PlotGrid', @_);
}

sub add_table {
    return shift->_add_child_class('EulaReport::Node::Table', 'EulaReport::Node::Table', @_);
}

sub add_table_group {
    return shift->_add_child_class('EulaReport::Node::Table', 'EulaReport::Node::TableGroup', @_);
}

sub add_description {
    return shift->_add_child_class('EulaReport::Node::Text', 'EulaReport::Node::Description', @_);
}

sub add_file_list {
    return shift->_add_child_class('EulaReport::Node::Text', 'EulaReport::Node::FileList', @_);
}

sub add_tab_group {
    return shift->_add_child_class('EulaReport::Node::Structure', 'EulaReport::Node::TabGroup', @_);
}

sub add_page_break {
    return shift->_add_child_class('EulaReport::Node::Structure', 'EulaReport::Node::PageBreak');
}



#===============================================================================
#  EulaReport::Node::PageBreak — 分页符（叶子节点）
#
#  对应 old: break
#
#  无数据字段。
#===============================================================================

package EulaReport::Node::PageBreak;

use strict;
use warnings;

use parent -norequire, 'EulaReport::Node';

sub new {
    my ($class, %data) = @_;

    my $self = $class->SUPER::new(%data);
    $self->{_leaf} = 1;
    return $self;
}

1;

__END__

=encoding utf8

=head1 NAME

EulaReport::Node::Structure — 结构类节点族

=head1 SYNOPSIS

    use EulaReport::Node::Structure;

    # 任意内容标签页组（容器）
    my $tg = EulaReport::Node::TabGroup->new(
        names       => ["标签 A", "标签 B"],
        orientation => 'horizontal',
    );
    $tg->add_image(file => "a.png", caption => "A");

    # 分页符（叶子）
    my $pb = EulaReport::Node::PageBreak->new();

=head1 DESCRIPTION

定义了两种结构控制节点：

=over 4

=item EulaReport::Node::TabGroup

任意内容标签页组。B<容器节点>，其 children 按顺序对应各标签页内容。
必要字段: B<names>[]（标签页名称数组）。
可选字段: B<orientation> (vertical/horizontal/child_vertical)。

=item EulaReport::Node::PageBreak

分页符。叶子节点，无数据字段。

=back

可选字段（含默认值）:

    TabGroup:  B<orientation> (默认 'vertical',
               可选 'horizontal' / 'child_vertical'),
               B<caption> / B<note> (默认 ''), B<help>, B<class>, B<id>
    PageBreak: 无字段
