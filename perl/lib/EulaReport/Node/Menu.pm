package EulaReport::Node::Menu;

use strict;
use warnings;

use parent 'EulaReport::Node';

use Eula::Utils::DEBUG qw(stop);

#===============================================================================
#  EulaReport::Node::Menu — 一级标题节点（容器）
#
#  渲染为 <h3>，编号格式 "1"
#===============================================================================

sub new {
    my ($class, %data) = @_;

    $class->_require_fields(\%data, qw(title));

    $data{check} //= undef;
    $data{help}  //= undef;
    $data{class} //= undef;
    $data{id}    //= undef;

    my $self = $class->SUPER::new(%data);
    $self->{_leaf} = 0;
    return $self;
}

#===============================================================================
#  Convenience methods — Menu 合法子节点：SubMenu / SSubMenu / NextMenu + 所有内容
#===============================================================================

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
#  EulaReport::Node::SubMenu — 二级标题节点（容器）
#
#  渲染为 <h5>，编号格式 "1.2"
#===============================================================================

package EulaReport::Node::SubMenu;

use strict;
use warnings;

use parent -norequire, 'EulaReport::Node';

sub new {
    my ($class, %data) = @_;

    $class->_require_fields(\%data, qw(title));

    $data{check} //= undef;
    $data{help}  //= undef;
    $data{class} //= undef;
    $data{id}    //= undef;

    my $self = $class->SUPER::new(%data);
    $self->{_leaf} = 0;
    return $self;
}

#===============================================================================
#  Convenience — SubMenu 合法子节点：SSubMenu / NextMenu + 所有内容（无 Menu/SubMenu）
#===============================================================================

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
#  EulaReport::Node::SSubMenu — 三级标题节点（容器）
#
#  渲染为 <h4>，编号格式 "1.2.1"
#===============================================================================

package EulaReport::Node::SSubMenu;

use strict;
use warnings;

use parent -norequire, 'EulaReport::Node';

sub new {
    my ($class, %data) = @_;

    $class->_require_fields(\%data, qw(title));

    $data{check} //= undef;
    $data{help}  //= undef;
    $data{class} //= undef;
    $data{id}    //= undef;

    my $self = $class->SUPER::new(%data);
    $self->{_leaf} = 0;
    return $self;
}

#===============================================================================
#  Convenience — SSubMenu 合法子节点：仅内容（最深层级，无菜单方法）
#===============================================================================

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
#  EulaReport::Node::NextMenu — 自动层级标题节点（容器）
#
#  与 Menu 的区别：渲染时不要求调用者指定层级，而是根据
#  Numbering 上下文自动判断应渲染为 Menu / SubMenu / SSubMenu。
#  这替代了旧 GDHR::HTML::next_level_menu() 方法。
#===============================================================================

package EulaReport::Node::NextMenu;

use strict;
use warnings;

use parent -norequire, 'EulaReport::Node';

sub new {
    my ($class, %data) = @_;

    $class->_require_fields(\%data, qw(title));

    $data{check} //= undef;
    $data{help}  //= undef;
    $data{class} //= undef;
    $data{id}    //= undef;

    my $self = $class->SUPER::new(%data);
    $self->{_leaf} = 0;
    return $self;
}

#===============================================================================
#  Convenience — NextMenu 合法子节点：add_next_menu + 所有内容（无显式 menu/submenu/ssubmenu）
#===============================================================================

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



1;

__END__

=encoding utf8

=head1 NAME

EulaReport::Node::Menu — 层级标题节点族

=head1 SYNOPSIS

    use EulaReport::Node::Menu;

    # 四种标题节点构造参数相同，仅层级语义不同
    my $menu = EulaReport::Node::Menu->new(title => "一级标题", check => 1);
    $menu->add_submenu(title => "二级标题")
         ->add_image(file => "p.png", caption => "示例图");

    my $next = EulaReport::Node::NextMenu->new(title => "自动层级");

=head1 DESCRIPTION

定义了四种标题节点：

=over 4

=item EulaReport::Node::Menu

一级标题。必要字段: B<title>。渲染为 <h3>。

=item EulaReport::Node::SubMenu

二级标题。必要字段: B<title>。渲染为 <h5>。

=item EulaReport::Node::SSubMenu

三级标题。必要字段: B<title>。渲染为 <h4>。

=item EulaReport::Node::NextMenu

自动层级标题。在 Numbering 阶段根据当前上下文自动决定渲染为
Menu / SubMenu / SSubMenu。必要字段: B<title>。

=back

所有标题节点均为容器节点，可包含下级标题节点或内容节点。

可选字段: B<check> (0/1/2, 状态图标), B<help> (帮助文档链接),
B<class> (CSS class), B<id> (HTML id)。
