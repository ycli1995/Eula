package EulaReport::Writer;

use strict;
use warnings;

use Eula::Utils::DEBUG qw(stop time_log);
use EulaReport::Config;

#===============================================================================
#  EulaReport::Writer — HTML 文档组装 + 写盘
#
#  职责：将渲染后的 body HTML + head 模板 + tail 模板 + Resource 懒加载 JS
#  组装为完整 HTML 文档，写入磁盘。
#
#  这是 EulaReport 分层架构的第五层（最外层）。
#
#  流程：
#    1. 构造 Writer（配置公司信息、管道类型等）
#    2. 调用 write()：传入 body HTML、Resource、Renderer
#    3. Writer 组装完整文档并写入 outdir/name.html
#===============================================================================

#---------------------------------------------------------------------------
#  new(%opts)
#
#    -outdir   => './report'        # 输出目录
#    -name     => 'index'           # 文件名（不含 .html）
#    -pipe     => 'RNA-Seq'         # 分析类型
#    -company  => 'Example Corp.'    # 公司简称
#    -url      => 'https://...'     # 公司网址
#    -labels   => { ... }           # 标签覆盖（默认英文）
#---------------------------------------------------------------------------
sub new {
    my ($class, %opts) = @_;

    stop("-outdir is required for Writer") unless $opts{-outdir};

    my $labels = $opts{-labels} || {};

    # 默认值单一来源：EulaReport::Config
    my $company  = EulaReport::Config->default_company();
    my $def_lbls = EulaReport::Config->default_labels();

    bless {
        outdir  => $opts{-outdir},
        name    => $opts{-name}    || 'index',
        pipe    => $opts{-pipe}    || '',
        company => $opts{-company} || $company->{name},
        url     => $opts{-url}     || $company->{url},
        labels  => {
            report_title       => $labels->{report_title}       || $def_lbls->{report_title},
            collapse           => $labels->{collapse}           || $def_lbls->{collapse},
            expand             => $labels->{expand}             || $def_lbls->{expand},
            back_to_home       => $labels->{back_to_home}       || $def_lbls->{back_to_home},
            visit_website      => $labels->{visit_website}      || $def_lbls->{visit_website},
            help_document      => $labels->{help_document}      || $def_lbls->{help_document},
            table_of_contents  => $labels->{table_of_contents}  || $def_lbls->{table_of_contents},
            search_placeholder => $labels->{search_placeholder} || $def_lbls->{search_placeholder},
            back_to_top        => $labels->{back_to_top}        || $def_lbls->{back_to_top},
        },
    }, $class;
}

#---------------------------------------------------------------------------
#  write(%opts) → $full_html
#
#    -body_html   => $html_string    # Renderer 产出的 body 内容
#    -resource    => $resource_obj   # Resource 实例（可选，生成懒加载 JS）
#    -renderer    => $renderer_obj   # Renderer 实例（读取容器计数）
#
#  返回完整 HTML 字符串，同时写入 $outdir/$name.html。
#---------------------------------------------------------------------------
sub write {
    my ($self, %opts) = @_;

    my $body_html = $opts{-body_html} || '';
    my $resource  = $opts{-resource};
    my $renderer  = $opts{-renderer};

    my $head = $self->_render_head();
    my $tail = $self->_render_tail($resource, $renderer);

    my $full = $head . $body_html . $tail;

    # 写入磁盘
    my $outdir = $self->{outdir};
    my $name   = $self->{name};
    my $path   = "$outdir/$name.html";

    open my $fh, '>', $path or stop("Cannot write $path: $!");
    print $fh $full;
    close $fh;

    time_log("Report written: $path");

    return $full;
}

#===============================================================================
#  Internal: HTML <head>
#===============================================================================

sub _render_head {
    my $self = shift;

    my $company  = $self->{company};
    my $pipe     = $self->{pipe};
    my $title    = $self->{labels}{report_title};
    my $collapse = $self->{labels}{collapse};
    my $expand   = $self->{labels}{expand};

    return <<HTML;
<!DOCTYPE HTML PUBLIC "-//W3C//DTD HTML 4.01 Transitional//EN" "http://www.w3.org/TR/html4/loose.dtd">
<html>
    <head>
        <!-- 基本信息 -->
        <meta http-equiv="Content-Type" content="text/html; charset=utf-8">
        <title>$company $title</title>

        <!-- CSS文档 -->
        <link rel="stylesheet" type="text/css" href="src/css/index.css" />
        <link rel="stylesheet" type="text/css" href="src/css/jquery.dataTables.min.css" />
        <link rel="stylesheet" type="text/css" href="src/css/report.css" />
        <link rel="stylesheet" type="text/css" href="src/css/jumpto.css" />
        <link rel="stylesheet" type="text/css" href="src/css/easy-responsive-tabs.css" />
        <link rel="stylesheet" type="text/css" href="src/css/toggle.css" />

        <!-- JS脚本 -->
        <script src="src/js/jquery-1.9.1-min.js"></script>
        <script src="src/js/modernizr-min.js"></script>
        <script src="src/js/jquery.jumpto.js"></script>
        <script src="src/js/toggle.js"></script>
        <script src="src/js/jquery.nicescroll-min.js"></script>
        <script src="src/js/easyResponsiveTabs-min.js"></script>
        <script src="src/js/show_help-min.js"></script>
        <script src="src/js/jquery.dataTables.min.js"></script>

    </head>
    <body>
        <section>
            <div id="header_banner">
            <div id="banner_logo"></div>
            <div id="banner_title">$company <span> $pipe </span> $title</div>
            <div id="banner_bg_image"></div>
            </div>
        </section>
        <div class="toggleNav">
            <span class="fold1">$collapse</span>
            <span class="fold2 close">$expand</span>
        </div>
        <div id="report_body">
HTML
}

#===============================================================================
#  Internal: HTML </body> tail + JS 初始化
#===============================================================================

sub _render_tail {
    my ($self, $resource, $renderer) = @_;

    my $url = $self->{url};

    # 容器计数
    my $vtabs  = $renderer ? $renderer->vtabs_cnt       : 0;
    my $htabs  = $renderer ? $renderer->htabs_cnt       : 0;
    my $cvtabs = $renderer ? $renderer->child_vtabs_cnt : 0;

    # 懒加载 JS
    my $back_to_top  = $self->{labels}{back_to_top};
    my $help_doc     = $self->{labels}{help_document};
    my $toc          = $self->{labels}{table_of_contents};
    my $search_label = $self->{labels}{search_placeholder};

    # 懒加载 JS
    my $lazy_js = '';
    if ($resource && $resource->mode eq 'lazy' && $resource->has_data) {
        $lazy_js = $resource->getpic_js();
    }

    return <<HTML;
        </div>

        <div id="goTop" style="display:none;">
            <a title="$back_to_top" class="backtotop">
                <img class="back-top" src="src/image/goTop.jpg">
            </a>
        </div>

        <!-- 帮助文档窗口 -->
        <div id="show_help">
            <h3>$help_doc</h3>
            <iframe id="help_page" name="help_page" src="$url"></iframe>
        </div>

        <!-- JS插件初始化 -->
        <script type="text/javascript">

            // ---- 标签页搜索 ----
            function search(value, id) {
                \$(id + ' li').each(function () {
                    var text = \$(this).text();
                    if (text.indexOf(value) == -1) {
                        \$(this).hide();
                    } else {
                        \$(this).show();
                    }
                });
            }

            // ---- 表格缩略悬浮 ----
            function messshow (info) {
                var str = '<div class="topBg"><div class="toppicBox"><div class="inBox" style="text-align:center;"><br><textarea class="pinfo" cols=56>' + info + '</textarea><br><br></div><img class="topClose" width="27" height="27" src="src/image/topclose.png" onclick="topclose()"></div></div>';
                \$("body").append(str);
            }
            function topclose() { \$(".topBg").remove(); }

            \$(function() {
                // 表格缩略显示
                \$(".abbrTab").each(function() {
                    var len  = \$(this).attr("data");
                    var mess = \$(this).text();
                    \$(this).attr("title", mess);
                    if (mess.length > len - 1) {
                        mess = mess.substring(0, len - 1);
                        mess += '<span class="brief">...</span>';
                    }
                    \$(this).html(mess);
                });
                \$(".brief").click(function() {
                    var info = \$(this).parent().attr("title");
                    messshow(info);
                });

                // DataTable 初始化
                \$(".func_table").DataTable({"ordering": false, "scrollX": true});
            });

            \$(document).ready(function() {
                // 目录初始化
                \$("#report_body").jumpto({
                    innerWrapper: "section",
                    firstLevel: "> h3",
                    secondLevel: "> h5",
                    offset: 0,
                    anchorTopPadding: 90,
                    animate: 600,
                    showTitle: "$toc",
                    closeButton: false
                });

                // 父级垂直标签页初始化
                for (var i = 1; i <= $vtabs; i++) {
                    \$('#resp-vtabs-list' + i).niceScroll({cursoropacitymax:0.5, cursorwidth:"8px"});
                    \$('#resp-vtabs-container' + i).niceScroll({cursoropacitymax:0.5, cursorwidth:"8px"});
                    \$('#parentVerticalTab' + i).easyResponsiveTabs({
                        type: 'vertical',
                        width: 'auto',
                        fit: true,
                        closed: 'accordion',
                        tabidentify: 'hor_' + i,
                        activate: function(event) {
                            var \$tab = \$(this);
                            var \$info = \$('#nested-tabInfo2');
                            var \$name = \$('span', \$info);
                            \$name.text(\$tab.text());
                            \$info.show();
                        }
                    });
                }

                // 父级水平标签页初始化
                for (var i = 1; i <= $htabs; i++) {
                    \$('#parentHorizontalTab' + i).easyResponsiveTabs({
                        type: 'default',
                        width: 'auto',
                        fit: true,
                        closed: 'accordion',
                        tabidentify: 'hor_' + i,
                        activate: function(event) {
                            var \$tab = \$(this);
                            var \$info = \$('#nested-tabInfo2');
                            var \$name = \$('span', \$info);
                            \$name.text(\$tab.text());
                            \$info.show();
                        }
                    });
                }

                // 子级垂直标签页初始化
                for (var i = 1; i <= $cvtabs; i++) {
                    \$('#child-vtabs-list' + i).niceScroll({cursoropacitymax:0.5, cursorwidth:"8px"});
                    \$('#child-vtabs-container' + i).niceScroll({cursoropacitymax:0.5, cursorwidth:"8px"});
                    \$('#ChildVerticalTab' + i).easyResponsiveTabs({
                        type: 'vertical',
                        width: 'auto',
                        fit: true,
                        tabidentify: 'ver_' + i,
                        activetab_bg: '#fff',
                        inactive_bg: '#F5F5F5',
                        active_border_color: '#c1c1c1',
                        active_content_border_color: '#5AB1D0'
                    });
                }
            });

            window.onload = function() {
                \$('.jumpto-first').css('max-height', 'calc(100vh - 150px)');
                \$('.jumpto-first').niceScroll({cursoropacitymax:0.5, cursorwidth:"6px", cursorborder:"0px"});
            };

            // 表格行悬浮高亮
            \$('.hl_table tr').has('td').each(function() {
                \$(this).attr('onmouseover', 'this.style.backgroundColor = "#DDDDDD"');
                \$(this).attr('onmouseout',  'this.style.backgroundColor = "#FFFFFF"');
            });
            \$('.func_table tr').has('td').each(function() {
                \$(this).attr('onmouseover', 'this.style.backgroundColor = "#DDDDDD"');
                \$(this).attr('onmouseout',  'this.style.backgroundColor = "#FFFFFF"');
            });

            // Logo 点击回顶部
            \$(".logo").click(function() { \$(window).scrollTop(0); });

            // DataTable 横向滚动时 caption 同步
            var width = \$('.func_table:eq(0)').parents('section').width();
            if (width < 200) { width = 1000; }
            \$(".func_table caption").css('width', width);
            \$(".func_table").parents('.dataTables_scrollBody').scroll(function() {
                \$(this).parent().find('caption').css('margin-left', \$(this).scrollLeft());
            });

        </script>

$lazy_js
    </body>
</html>
HTML
}

#===============================================================================
#  Accessors
#===============================================================================

sub outdir  { shift->{outdir} }
sub name    { shift->{name} }
sub pipe    { shift->{pipe} }
sub company { shift->{company} }

1;

__END__

=encoding utf8

=head1 NAME

EulaReport::Writer — HTML 文档组装 + 写盘

=head1 SYNOPSIS

    use EulaReport::Writer;

    my $writer = EulaReport::Writer->new(
        -outdir  => './my_report',
        -pipe    => 'Meta Genome',
        -company => '示例公司',
    );

    $writer->write(
        -body_html => $html,
        -resource  => $resource,
        -renderer  => $renderer,
    );

=head1 DESCRIPTION

Writer 是 EulaReport 分层架构的第五层（最外层），负责：

=over 4

=item 组装完整 HTML 文档

将 Renderer 产出的 body HTML 嵌入完整的 C<E<lt>htmlE<gt>> 文档壳中，
包括 C<E<lt>headE<gt>>（CSS/JS 引用 + meta 标签）和 body 尾部的 JS 初始化代码。

=item JS 插件初始化

根据 Renderer 的容器计数器（vtabs_cnt / htabs_cnt / child_vtabs_cnt），
生成对应数量的 easyResponsiveTabs / niceScroll 初始化循环。

=item 懒加载集成

从 Resource 获取 C<getpic_js()> 内联代码段，嵌入 C<E<lt>/bodyE<gt>> 之前。

=item 写入磁盘

将完整 HTML 写入 C<outdir/name.html>。

=back

=head1 SEE ALSO

L<EulaReport::Renderer::HTML>, L<EulaReport::Resource>
