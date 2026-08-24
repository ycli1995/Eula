package EulaReport::Numbering;

use strict;
use warnings;

use Eula::Utils::DEBUG qw(stop);

#===============================================================================
#  EulaReport::Numbering — 独立的编号遍历器
#
#  职责：遍历节点树，维护计数器，为每个可编号节点注入 number 属性。
#
#  这不是渲染——Numbering 只产出纯文本编号（如 "Fig 1-2-3"），
#  不包含任何 HTML 标签或样式。HTML 格式化由 Renderer 负责。
#
#  编号规则（对齐旧 GDHR 行为）：
#    Menu        → "1", "2" ...
#    SubMenu     → "1.1", "1.2" ...
#    SSubMenu    → "1.1.1", "1.1.2" ...
#    NextMenu    → 根据上下文自动选择层级
#    所有 Image*  → "Fig M-SM-IMG"  (共享同一个 img 计数器)
#    Table/TableGroup → "Tab M-SM-TAB"  (共享同一个 tab 计数器)
#    Description, FileList, TabGroup, PageBreak → 不编号
#
#  计数器重置规则：
#    进入 Menu     → submenu_cnt=0, img_cnt=0, tab_cnt=0
#    进入 SubMenu  → ssubmenu_cnt=0, img_cnt=0, tab_cnt=0
#    进入 SSubMenu → img/tab 不重置（历史行为：注释掉了重置逻辑）
#===============================================================================

sub new {
    my $class = shift;

    bless {
        _level       => 0,   # 0=none, 1=at-menu, 2=at-submenu, 3=at-ssubmenu
        _menu_cnt     => 0,
        _submenu_cnt  => 0,
        _ssubmenu_cnt => 0,
        _img_cnt      => 0,
        _tab_cnt      => 0,
    }, $class;
}

#---------------------------------------------------------------------------
#  apply($section_node)
#
#  对章节节点树执行编号注入。遍历完成后，每个可编号节点
#  可通过 $node->get('number') 获取其编号字符串。
#---------------------------------------------------------------------------
sub apply {
    my ($self, $section) = @_;

    stop("apply() expects a node, got nothing") unless defined $section;

    $self->_number_node($section);

    return $self;
}

#===============================================================================
#  Internal: node dispatch
#===============================================================================

# 类型名 → 处理方法 的映射表
my %_HANDLER = (
    menu          => '_number_menu',
    submenu       => '_number_submenu',
    ssubmenu      => '_number_ssubmenu',
    nextmenu      => '_number_nextmenu',

    # 所有图片类型共享同一个计数器
    image         => '_number_figure',
    imagepair     => '_number_figure',
    imagegrid     => '_number_figure',
    imagepairgrid => '_number_figure',
    imagematrix   => '_number_figure',
    plotgrid      => '_number_figure',

    # 所有表格类型共享同一个计数器
    table        => '_number_table_obj',
    tablegroup   => '_number_table_obj',
);

sub _number_node {
    my ($self, $node) = @_;

    my $type   = $node->type;
    my $method = $_HANDLER{$type};

    if ($method && $self->can($method)) {
        $self->$method($node);
    }

    # 递归子节点
    if (!$node->is_leaf) {
        foreach my $child ($node->children) {
            $self->_number_node($child);
        }
    }
}

#===============================================================================
#  Type handlers — 菜单层级
#===============================================================================

sub _number_menu {
    my ($self, $node) = @_;

    $self->{_level} = 1;
    $self->{_menu_cnt}++;
    $self->{_submenu_cnt}  = 0;
    $self->{_ssubmenu_cnt} = 0;
    $self->{_img_cnt} = 0;
    $self->{_tab_cnt} = 0;

    $node->set(number => $self->{_menu_cnt});
}

sub _number_submenu {
    my ($self, $node) = @_;

    $self->{_level} = 2;
    $self->{_submenu_cnt}++;
    $self->{_ssubmenu_cnt} = 0;
    $self->{_img_cnt} = 0;
    $self->{_tab_cnt} = 0;

    my $num = $self->{_menu_cnt} . '.' . $self->{_submenu_cnt};
    $node->set(number => $num);
}

sub _number_ssubmenu {
    my ($self, $node) = @_;

    $self->{_level} = 3;
    $self->{_ssubmenu_cnt}++;
    # 注意: _img_cnt / _tab_cnt 不重置（对齐旧 GDHR 中被注释掉的逻辑）

    my $num = $self->{_menu_cnt} . '.'
            . $self->{_submenu_cnt} . '.'
            . $self->{_ssubmenu_cnt};
    $node->set(number => $num);
}

#---------------------------------------------------------------------------
#  NextMenu — 根据当前上下文自动选择层级
#
#    _level == 0  → 还没有任何菜单 → 当作 Menu
#    _level == 1  → 在 Menu 之下   → 当作 SubMenu
#    _level == 2  → 在 SubMenu 之下 → 当作 SSubMenu
#    _level == 3  → 已是最深层级   → 报错
#---------------------------------------------------------------------------
sub _number_nextmenu {
    my ($self, $node) = @_;

    if ($self->{_level} == 0) {
        $self->_number_menu($node);
    } elsif ($self->{_level} == 1) {
        $self->_number_submenu($node);
    } elsif ($self->{_level} == 2) {
        $self->_number_ssubmenu($node);
    } else {
        stop("NextMenu: already at deepest level (ssubmenu), cannot auto-advance");
    }
}

#===============================================================================
#  Type handlers — 图片/图表（共享 img_cnt）
#===============================================================================

sub _number_figure {
    my ($self, $node) = @_;

    $self->{_img_cnt}++;

    my $m  = $self->{_menu_cnt};
    my $sm = $self->{_submenu_cnt};
    my $im = $self->{_img_cnt};

    $node->set(number_raw => "$m-$sm-$im");
    $node->set(number     => "Fig $m-$sm-$im");
}

#===============================================================================
#  Type handlers — 表格（共享 tab_cnt）
#===============================================================================

sub _number_table_obj {
    my ($self, $node) = @_;

    $self->{_tab_cnt}++;

    my $m  = $self->{_menu_cnt};
    my $sm = $self->{_submenu_cnt};
    my $tb = $self->{_tab_cnt};

    $node->set(number_raw => "$m-$sm-$tb");
    $node->set(number     => "Tab $m-$sm-$tb");
}

#===============================================================================
#  Public: 查询当前编号状态（供调试或外部使用）
#===============================================================================

sub menu_cnt     { shift->{_menu_cnt} }
sub submenu_cnt  { shift->{_submenu_cnt} }
sub ssubmenu_cnt { shift->{_ssubmenu_cnt} }
sub img_cnt      { shift->{_img_cnt} }
sub tab_cnt      { shift->{_tab_cnt} }
sub level        { shift->{_level} }

1;

__END__

=encoding utf8

=head1 NAME

EulaReport::Numbering — 节点树独立编号遍历器

=head1 SYNOPSIS

    use EulaReport::Node::Section;
    use EulaReport::Numbering;

    # 构建节点树
    my $section = EulaReport::Node::Section->new(id => "intro");
    my $menu = $section->add_menu(title => "概述");
    my $image = $menu->add_submenu(title => "详情")
                     ->add_image(file => "p.png", caption => "示例图");

    # 独立执行编号
    EulaReport::Numbering->new->apply($section);

    # 编号已注入节点
    say $menu->get('number');      # "1"
    say $image->get('number');     # "Fig 1-1-1"
    say $image->get('number_raw'); # "1-1-1"（不含前缀的原始编号）

=head1 DESCRIPTION

Numbering 是 EulaReport 分层架构的第二层，位于数据模型（Node）和渲染（Renderer）之间。

它独立遍历节点树，维护 5 个计数器（menu / submenu / ssubmenu / img / tab），
根据节点类型和当前上下文计算编号，并通过 C<< $node->set(number => ...) >>
将编号注入节点。注入完成后，节点携带最终编号，供后续 Renderer 直接读取。

编号前缀 C<Fig> / C<Tab> 当前为硬编码常量。

=head2 设计原则

=over 4

=item 与渲染无关

Numbering 只产出纯文本编号字符串，不包含 HTML 标签或 CSS 样式。
HTML 格式化由 Renderer 层负责。

=item 一次遍历，全部注入

apply() 深度优先遍历树一次，即可为所有节点注入编号，
无需多次遍历或异步回调。

=item 显式层级追踪

使用 C<_level> 状态变量明确追踪当前所在的菜单层级，
替代旧 GDHR 中隐式的 C<which_menu()> 推断。

=item 计数器内聚

所有计数器的递增/重置逻辑集中在 Numbering 一个模块中，
而非散落在 HTML.pm 的 30+ 个方法里。

=back

=head2 计数器重置规则

    进入 Menu     → submenu_cnt / ssubmenu_cnt / img_cnt / tab_cnt 归零
    进入 SubMenu  → ssubmenu_cnt / img_cnt / tab_cnt 归零
    进入 SSubMenu → 不重置（历史行为：对齐旧 GDHR 被注释掉的逻辑）

=head2 编号格式

    节点类型              编号示例
    ─────────            ──────────
    Menu                 "1"
    SubMenu              "1.1"
    SSubMenu             "1.1.1"
    Image / ImagePair / ImageGrid / ImagePairGrid / ImageMatrix / PlotGrid
                         "Fig 1-1-1"   (number_raw: "1-1-1")
    Table / TableGroup   "Tab 1-1-1"   (number_raw: "1-1-1")
    Description          不编号
    FileList             不编号
    TabGroup             不编号
    PageBreak            不编号

=head1 METHODS

=over 4

=item B<new()>

构造编号器实例，所有计数器初始化为 0。

=item B<apply($section_node)>

对节点树执行深度优先编号注入。完成后每个可编号节点获得 C<number> 和
C<number_raw> 属性。返回自身以支持链式调用。

C<$section_node> 必须为已定义的节点，否则报错。

B<注意>：同一实例重复调用 apply() 不会重置计数器，编号会继续累加。
如需重新编号，请新建一个 Numbering 实例。

=item B<menu_cnt()> / B<submenu_cnt()> / B<ssubmenu_cnt()> / B<img_cnt()> / B<tab_cnt()> / B<level()>

查询当前计数器状态（供调试或外部使用）。

=back

=head1 SEE ALSO

L<EulaReport::Node> — 节点数据模型
L<EulaReport::Renderer::HTML> — HTML 渲染器（消费注入的编号）
