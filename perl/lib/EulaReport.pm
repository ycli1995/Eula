package EulaReport;

use strict;
use warnings;

our $VERSION = '0.1.0';

#===============================================================================
#  EulaReport — 新一代 Perl HTML 报告生成框架
#
#  设计原则：
#    1. 节点树是纯数据（Node 子模块），不包含渲染逻辑
#    2. 编号由独立的 Numbering 模块完成
#    3. HTML 生成由独立的 Renderer 模块完成（纯函数，无副作用）
#    4. 资源管理（CSS/JS/图片复制、懒加载 JSON）由 Resource 模块负责
#    5. EulaReport.pm 是一键导入器：use EulaReport 后所有子模块即可用
#
#  典型用法：参见 __END__ 后的 POD 文档。
#===============================================================================

# 节点树基础
use EulaReport::Node;
use EulaReport::Node::Section;
use EulaReport::Node::Menu;
use EulaReport::Node::Image;
use EulaReport::Node::Table;
use EulaReport::Node::Text;
use EulaReport::Node::Structure;

# 功能层
use EulaReport::Config;
use EulaReport::Numbering;
use EulaReport::Renderer::HTML;
use EulaReport::Resource;
use EulaReport::Writer;

#---------------------------------------------------------------------------
#  new_config(%opts) → $config
#
#  便捷构造 EulaReport::Config 实例。
#  接受的参数与 EulaReport::Config->new() 完全一致：
#
#    company        => { name, fullname, url, logo }
#    pipe           => 'RNA-Seq'
#    locale         => 'en' | 'zh'
#    labels         => { ... }      # optional overrides
#    extra_css_dir   => '...'       # optional
#    extra_image_dir => '...'       # optional
#
#  返回 EulaReport::Config 实例，用户可继续修改其字段。
#---------------------------------------------------------------------------
sub new_config {
    my ($class, %opts) = @_;
    return EulaReport::Config->new(%opts);
}

1;

__END__

=encoding utf8

=head1 NAME

EulaReport — Perl HTML 报告生成框架

=head1 SYNOPSIS

    use EulaReport;   # 一键加载所有子模块

    # 初始化配置
    my $config = EulaReport->new_config(
        company => { name => 'Example Corp.', url => 'https://...', logo => 'logo.png' },
        pipe    => 'RNA-Seq',
        locale  => 'zh',
        extra_css_dir   => 'conf/company/example/css',
        extra_image_dir => 'conf/company/example/image',
    );

    # 构建节点树
    my $section = EulaReport::Node::Section->new(id => "intro");
    $section->add_menu(title => "概述")
            ->add_submenu(title => "基本信息")
            ->add_image(file => "plot.png", caption => "示例图");

    # 部署资源
    my $resource = EulaReport::Resource->new(
        -outdir          => './output',
        -extra_css_dir   => $config->extra_css_dir,
        -extra_image_dir => $config->extra_image_dir,
    );
    $resource->deploy();

    # 编号 → 渲染 → 写盘
    my $numbering = EulaReport::Numbering->new();
    $numbering->apply($section);

    my $renderer = EulaReport::Renderer::HTML->new(
        -company => $config->company_name,
    );
    my $body = $renderer->render($section);

    my $writer = EulaReport::Writer->new(
        -outdir  => './output',
        -name    => 'index',
    );
    $writer->write($body, $resource, $renderer);

=head1 DESCRIPTION

EulaReport 是 Eula 项目中 GDHR 的下一代替代方案，
采用"数据模型 → 编号 → 渲染 → 输出"的分层架构。

=head2 五层架构

=over 4

=item L<EulaReport::Node> — 类型化节点树（纯数据，不含渲染逻辑）

子模块：Section, Menu, SubMenu, SSubMenu, NextMenu, Image, ImagePair,
ImageGrid, ImagePairGrid, ImageMatrix, PlotGrid, Table, TableGroup,
Description, FileList, TabGroup, PageBreak

=item L<EulaReport::Numbering> — 独立编号（遍历节点树，注入编号属性）

=item L<EulaReport::Renderer::HTML> — 纯 HTML 生成（纯函数，无副作用）

=item L<EulaReport::Resource> — 资源管理（CSS/JS/图片复制 + 懒加载 JSON）

=item L<EulaReport::Writer> — 文档组装 + 写盘

=back

=head2 便捷方法

=over 4

=item B<new_config(%opts)>

便捷构造 L<EulaReport::Config> 实例。接收公司信息、管道类型、语言等配置，
返回 EulaReport::Config 对象。

=back

=head1 SEE ALSO

L<EulaReport::Config>, L<EulaReport::Numbering>, L<EulaReport::Resource>,
L<EulaReport::Renderer::HTML>, L<EulaReport::Writer>

L<GDHR> — 旧版报告模块，EulaReport 为其继任者。

=cut
