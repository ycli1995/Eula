package EulaReport::Node::Section;

use strict;
use warnings;

use parent 'EulaReport::Node';

use Eula::Utils::DEBUG qw(stop);

#===============================================================================
#  EulaReport::Node::Section — 报告章节节点（容器）
#
#  对应报告中的一个独立章节，是 Menu 等节点的直接父容器。
#  渲染时会产生一个新的 <section> 块。
#
#  Required: -id
#  Optional:  -page_break (0/1, 是否在 section 结束后分页并显示公司信息)
#             -page_head  (0/1, 是否在 section 结束后显示公司信息，默认 0)
#             -class      (CSS class)
#
#  注意：page_break/page_head 控制在 section 结束时的行为，
#  而非开始处。Section A 设 page_break=1 表示 A 的内容渲染完后换页。
#===============================================================================

sub new {
    my ($class, %data) = @_;

    $class->_require_fields(\%data, qw(id));

    $data{page_break} //= 0;
    $data{page_head}  //= 0;

    my $self = $class->SUPER::new(%data);
    $self->{_leaf} = 0;
    return $self;
}

#---------------------------------------------------------------------------
#  Convenience: add_child auto-wrapped for Section-level additions.
#  All child-add methods return the child for chaining.
#---------------------------------------------------------------------------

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

sub add_plot_grid {
    return shift->_add_child_class('EulaReport::Node::Image', 'EulaReport::Node::PlotGrid', @_);
}

sub add_page_break {
    return shift->_add_child_class('EulaReport::Node::Structure', 'EulaReport::Node::PageBreak');
}

1;

__END__

=encoding utf8

=head1 NAME

EulaReport::Node::Section — 报告章节节点

=head1 SYNOPSIS

    my $section = EulaReport::Node::Section->new(
        id          => "introduction",
        page_break  => 0,
    );

    $section->add_menu(title => "概述")
            ->add_submenu(title => "基本信息")
            ->add_image(file => "plot.png", caption => "示例图");

=head1 DESCRIPTION

Section 是报告树中 Menu 等节点的直接父容器，对应报告中的一个独立章节。

除了通用的 add_child() 外，Section 还提供了一组便捷方法
（add_menu, add_image, add_table 等），这些方法自动构造对应类型的
节点并添加到子节点列表中。

page_break / page_head 控制在 section 结束时的行为：
- page_break=1：section 内容之后插入分页符 + 公司页眉
- page_head=1：section 内容之后仅插入公司页眉
默认均为 0，即 section 结束后不做额外操作。

=head1 FIELDS

    Required:  id
    Optional:  page_break (0/1, 默认 0, section 结束后换页)
               page_head  (0/1, 默认 0, section 结束后显示公司页眉)
               class      (CSS class)
