package EulaReport::Renderer::HTML;

use strict;
use warnings;

use Eula::Utils::DEBUG qw(stop time_log);
use EulaReport::Config;
use File::Basename qw(basename);
use POSIX qw(ceil);

#===============================================================================
#  EulaReport::Renderer::HTML — 纯 HTML 生成器
#
#  职责：接收已编号的节点树 + 渲染配置 → 输出 HTML 字符串。
#  无副作用，不修改节点，不写文件。
#
#  渲染模式：
#    inline — <img src="...">（图片直接加载）
#    lazy   — <img data-src="...">（懒加载，后续由 JS + pic.js 激活）
#
#  内部状态（仅限 DOM 容器 ID 计数，每次 new() 重置）：
#    _vtabs_cnt       — 垂直标签页容器计数
#    _htabs_cnt       — 水平标签页容器计数
#    _child_vtabs_cnt — 子垂直标签页容器计数
#===============================================================================

#---------------------------------------------------------------------------
#  new(%opts)
#
#    -company          => 'Example Corp.'             # 公司简称（banner 标题）
#    -company_fullname => 'Example Corp. Ltd.'
#                                                   # 公司全称（章节页眉）
#    -url              => 'https://www.example.com'
#    -logo             => 'logo.png'
#    -labels           => { back_to_home => 'Home', visit_website => 'Visit Website' }
#    -mode             => 'inline' | 'lazy'          # 若传 -resource，两者 mode 必须一致
#---------------------------------------------------------------------------
sub new {
    my ($class, %opts) = @_;

    my $labels = $opts{-labels} || {};

    # 默认值单一来源：EulaReport::Config
    my $company  = EulaReport::Config->default_company();
    my $def_lbls = EulaReport::Config->default_labels();

    my $mode     = $opts{-mode} || EulaReport::Config->default_mode();
    my $resource = $opts{-resource};

    # mode 一致性：Renderer 与 Resource 的模式必须相同，
    # 否则懒加载注册会静默失效
    if ($resource && $resource->mode ne $mode) {
        stop("Renderer mode [$mode] does not match resource mode [", $resource->mode, "]");
    }

    bless {
        company          => $opts{-company}          || $company->{name},
        company_fullname => $opts{-company_fullname} || $company->{fullname},
        url              => $opts{-url}              || $company->{url},
        logo             => $opts{-logo}             || $company->{logo},
        labels           => {
            back_to_home       => $labels->{back_to_home}       || $def_lbls->{back_to_home},
            visit_website      => $labels->{visit_website}      || $def_lbls->{visit_website},
            search_placeholder => $labels->{search_placeholder} || $def_lbls->{search_placeholder},
        },
        mode             => $mode,
        resource         => $resource,
        _vtabs_cnt       => 0,
        _htabs_cnt       => 0,
        _child_vtabs_cnt => 0,
    }, $class;
}

#===============================================================================
#  Dispatch table — 节点类型 → 渲染方法
#===============================================================================
my %_DISPATCH = (
    section         => '_render_section',
    menu            => '_render_menu',
    submenu         => '_render_submenu',
    ssubmenu        => '_render_ssubmenu',
    nextmenu        => '_render_nextmenu',

    image           => '_render_image',
    imagepair       => '_render_image_pair',
    imagegrid       => '_render_image_grid',
    imagepairgrid   => '_render_image_pair_grid',
    imagematrix     => '_render_image_matrix',
    plotgrid        => '_render_plot_grid',

    table           => '_render_table',
    tablegroup      => '_render_table_group',

    description     => '_render_description',
    filelist        => '_render_file_list',

    tabgroup        => '_render_tab_group',
    pagebreak       => '_render_page_break',
);

#---------------------------------------------------------------------------
#  render($node) → $html_string
#
#  主入口。根据节点类型分派到对应的渲染方法，容器节点自动递归子节点。
#---------------------------------------------------------------------------
sub render {
    my ($self, $node) = @_;
    return '' unless defined $node;

    my $type = $node->type;
    my $method = $_DISPATCH{$type};

    if ($method && $self->can($method)) {
        return $self->$method($node);
    }

    # 未注册的节点类型：静默跳过
    return '';
}

#===============================================================================
#  Internal helpers
#===============================================================================

# 将 key => value 对转为 HTML 属性字符串
sub _attrs {
    my (@pairs) = @_;
    my @parts;
    while (@pairs >= 2) {
        my ($k, $v) = (shift @pairs, shift @pairs);
        next unless defined $v && $v ne '';
        $k =~ s/^-//;
        if ($v =~ /^\d+$/) {
            push @parts, "$k=$v";
        } else {
            push @parts, qq($k="$v");
        }
    }
    return join ' ', @parts;
}

# 帮助图标
sub _help_icon {
    my ($self, $help) = @_;
    return '' unless defined $help && $help ne '';
    return qq(<a href="src/doc/$help" target="help_page" onclick="show_help();">)
         . qq(<img src="src/image/help.png" class="help_logo"></a>);
}

# 检查图标 (0=no, 1=yes, 2=warn)
my %_CHECK_ICON = (
    1 => qq(<img class="check_icon" src="src/image/yes.png">),
    2 => qq(<img class="check_icon" src="src/image/warn.png">),
    0 => qq(<img class="check_icon" src="src/image/no.png">),
);
sub _check_icon {
    my ($check) = @_;
    return '' unless defined $check && exists $_CHECK_ICON{$check};
    return $_CHECK_ICON{$check};
}

# 根据渲染模式返回 img 的 src 属性名
sub _src_attr {
    my $self = shift;
    return $self->{mode} eq 'lazy' ? 'data-src' : 'src';
}

# 递归渲染子节点并拼接 HTML
sub _render_children {
    my ($self, $node) = @_;
    return '' if $node->is_leaf;
    return join '', map { $self->render($_) } $node->children;
}

# 规范化图片路径（去掉 ../ 前缀，加 src/image/）
sub _norm_img_path {
    my $path = shift;
    $path =~ s/^\.\.\///;
    $path =~ s/^image\//src\/image\//;
    return $path;
}

# 公司页眉
sub _company_header {
    my $self = shift;
    my $logo    = $self->{logo};
    my $url     = $self->{url};
    my $company = $self->{company_fullname};
    my $home    = $self->{labels}{back_to_home};
    my $visit   = $self->{labels}{visit_website};
    return <<HTML;
<p class="head">
    <a href="#" title="$home"><img class="logo" align="left" src="src/image/$logo" width=150 heigth=70/></a>
    <a href="$url" title="$visit" target="_blank">$company</a>
    <hr />
</p>
<br /><br />
HTML
}

#===============================================================================
#  Type renderers — 结构节点
#===============================================================================

sub _render_section {
    my ($self, $node) = @_;

    my $id         = $node->get('id')         || '';
    my $page_break = $node->get('page_break') || 0;
    my $page_head  = $node->get('page_head')  || 0;
    my $class      = $node->get('class')      || 'normal_content';

    my $children = $self->_render_children($node);

    # page_break / page_head 在 section 结束时添加（后缀），而非开始处。
    # 这样每个 section 控制的是"自己结束后是否换页/显示公司信息"，
    # 更符合直觉：section A 的 page_break 意味着 A 之后换页。
    my $suffix = '';
    if ($page_break) {
        $suffix .= qq(<div style="page-break-after:always;"></div>\n);
        $suffix .= $self->_company_header();
    } elsif ($page_head) {
        $suffix .= $self->_company_header();
    }

    return qq(<section id="$id" class="$class">\n)
         . $children
         . qq(</section>\n)
         . $suffix;
}

#===============================================================================
#  Type renderers — 标题节点
#===============================================================================

sub _render_menu {
    my ($self, $node) = @_;

    my $title  = $node->get('title') || '';
    my $number = $node->get('number') || '';
    my $check  = $node->get('check');
    my $help   = $node->get('help');
    my $class  = $node->get('class');
    my $id     = $node->get('id');

    my $check_icon = _check_icon($check);
    my $help_icon  = $self->_help_icon($help);
    my $attrs      = _attrs(-class => $class, -id => $id);
    my $children   = $self->_render_children($node);

    # Menu 渲染为独立的 <section> 容器。
    # 目录插件 jumpto 的分组约定（与旧 GDHR 每 section 一个 menu 的结构一致）：
    # 一级标题与其二级标题必须共享且独占同一个父容器。
    # 若多个 Menu 扁平排在同一 section 下，jumpto 会把所有 h5
    # 归到每个 h3 下，导致目录错乱。
    return qq(<section>\n<h3 $attrs>$number $title$check_icon$help_icon</h3>\n)
         . $children
         . qq(</section>\n);
}

sub _render_submenu {
    my ($self, $node) = @_;

    my $title  = $node->get('title') || '';
    my $number = $node->get('number') || '';
    my $check  = $node->get('check');
    my $help   = $node->get('help');
    my $class  = $node->get('class');
    my $id     = $node->get('id');

    my $check_icon = _check_icon($check);
    my $help_icon  = $self->_help_icon($help);
    my $attrs      = _attrs(-class => $class, -id => $id);
    my $children   = $self->_render_children($node);

    return qq(<h5 $attrs>$number $title$check_icon$help_icon</h5>\n)
         . $children;
}

sub _render_ssubmenu {
    my ($self, $node) = @_;

    my $title  = $node->get('title') || '';
    my $number = $node->get('number') || '';
    my $check  = $node->get('check');
    my $help   = $node->get('help');
    my $class  = $node->get('class');
    my $id     = $node->get('id');

    my $check_icon = _check_icon($check);
    my $help_icon  = $self->_help_icon($help);
    my $attrs      = _attrs(-class => $class, -id => $id);
    my $children   = $self->_render_children($node);

    return qq(<h4 $attrs>$number $title$check_icon$help_icon</h4>\n)
         . $children;
}

sub _render_nextmenu {
    my ($self, $node) = @_;

    # NextMenu 的层级已在 Numbering 中确定，渲染方式与对应层级一致
    # 根据 number 格式判断：纯数字→Menu, X.Y→SubMenu, X.Y.Z→SSubMenu
    my $number = $node->get('number') || '';

    if ($number =~ /^\d+\.\d+\.\d+$/) {
        return $self->_render_ssubmenu($node);
    } elsif ($number =~ /^\d+\.\d+$/) {
        return $self->_render_submenu($node);
    } else {
        return $self->_render_menu($node);
    }
}

#===============================================================================
#  Type renderers — 图片节点
#===============================================================================

sub _render_image {
    my ($self, $node) = @_;

    my $file    = _norm_img_path($node->get('file'));
    my $caption = $node->get('caption') || '';
    my $number  = $node->get('number') || '';
    my $width   = $node->get('width')   || 'auto';
    my $help    = $node->get('help');
    my $src     = $self->_src_attr();
    my $help_icon = $self->_help_icon($help);

    return <<HTML;
<table class="pic_table">
    <tr>
        <td><a href="$file" target="_blank"><img $src="$file" width="$width"/></a></td>
    </tr>
    <tr>
        <td class="img_title">$number $caption$help_icon</td>
    </tr>
</table>
<br />
HTML
}

sub _render_image_pair {
    my ($self, $node) = @_;

    my $file1 = _norm_img_path($node->get('file1'));
    my $file2 = _norm_img_path($node->get('file2'));
    my $cap1  = $node->get('caption1') || '';
    my $cap2  = $node->get('caption2') || '';
    my $num1  = $node->get('number')   || '';   # 共享编号
    my $space = $node->get('space')    || 10;
    my $help1 = $node->get('help1');
    my $help2 = $node->get('help2');
    my $w     = (100 - $space) / 2;
    my $src   = $self->_src_attr();
    my $h1    = $self->_help_icon($help1);
    my $h2    = $self->_help_icon($help2);

    return <<HTML;
<table class="pic_table">
    <tr>
        <td style="width: $w%"><a href="$file1" target="_blank"><img $src="$file1" /></a></td>
        <td style="width: ${space}%"></td>
        <td style="width: $w%"><a href="$file2" target="_blank"><img $src="$file2" /></a></td>
    </tr>
    <tr>
        <td class="img_title">$num1 $cap1$h1</td>
        <td></td>
        <td class="img_title">$num1 $cap2$h2</td>
    </tr>
</table>
<br />
HTML
}

sub _render_image_grid {
    my ($self, $node) = @_;

    my $files   = $node->get('files')   || [];
    my $names   = $node->get('names')   || [];
    my $caption = $node->get('caption') || '';
    my $note    = $node->get('note')    || '';
    my $number  = $node->get('number')  || '';
    my $help    = $node->get('help');
    my $src     = $self->_src_attr();
    my $help_icon = $self->_help_icon($help);

    $self->{_vtabs_cnt}++;
    my $n = $self->{_vtabs_cnt};

    # Resource: register images for lazy loading
    if ($self->{resource} && $self->{mode} eq 'lazy') {
        $self->{resource}->add_vertab_images($n, $files);
    }

    # 标签页名称列表
    my $names_li = join "\n", map { "<li>$_</li>" } @$names;

    # 图片 div（非懒加载模式下生成）
    my $images_div = '';
    unless ($self->{mode} eq 'lazy') {
        $images_div = join "\n", map {
            my $f = _norm_img_path($_);
            qq(        <div><a href="$f" target="_blank"><img $src="$f" /></a></div>)
        } @$files;
    }

    # 图片标题
    my $title_html = _img_title_block($number, $caption, $note, $help_icon);

    return <<HTML;
<div id="parentVerticalTab$n" class="VerticalTab">
    <div style="text-align:left;margin-bottom:10px;">
        <input class="iput" placeholder="${\$self->{labels}{search_placeholder}}"
            oninput="search(this.value,'#resp-vtabs-list$n')">
    </div>
    <ul id="resp-vtabs-list$n" class="resp-tabs-list hor_$n">
$names_li
    </ul>
    <div id="resp-vtabs-container$n" class="resp-tabs-container hor_$n">
$images_div
    </div>
    $title_html
</div>
<br />
HTML
}

sub _render_image_pair_grid {
    my ($self, $node) = @_;

    my $files1  = $node->get('files1')  || [];
    my $files2  = $node->get('files2')  || [];
    my $names   = $node->get('names')   || [];
    my $descs1  = $node->get('descs1');
    my $descs2  = $node->get('descs2');
    my $caption = $node->get('caption') || '';
    my $note    = $node->get('note')    || '';
    my $number  = $node->get('number')  || '';
    my $help    = $node->get('help');
    my $src     = $self->_src_attr();
    my $help_icon = $self->_help_icon($help);

    $self->{_vtabs_cnt}++;
    my $n = $self->{_vtabs_cnt};

    # Resource: register tab pairs for lazy loading
    if ($self->{resource} && $self->{mode} eq 'lazy') {
        my @pairs;
        for my $i (0 .. $#$files1) {
            push @pairs, [
                $files1->[$i],
                ($descs1 && $descs1->[$i] ? $descs1->[$i] : ''),
                $files2->[$i],
                ($descs2 && $descs2->[$i] ? $descs2->[$i] : ''),
            ];
        }
        $self->{resource}->add_tab_pairs($n, \@pairs);
    }

    my $names_li = join "\n", map { "<li>$_</li>" } @$names;

    my $images_div = '';
    unless ($self->{mode} eq 'lazy') {
        for my $i (0 .. $#$files1) {
            my $f1 = _norm_img_path($files1->[$i]);
            my $f2 = _norm_img_path($files2->[$i]);
            my $d1 = $descs1 && $descs1->[$i] ? "<p>$descs1->[$i]</p>" : '';
            my $d2 = $descs2 && $descs2->[$i] ? "<p>$descs2->[$i]</p>" : '';
            $images_div .= <<HTML;
        <div>
<table class="pic_table">
        <tr>
            <td><a href="$f1" target="_blank"><img $src="$f1" /></a>$d1</td>
            <td><a href="$f2" target="_blank"><img $src="$f2" /></a>$d2</td>
        </tr>
</table>
        </div>
HTML
        }
    }

    my $title_html = _img_title_block($number, $caption, $note, $help_icon);

    return <<HTML;
<div id="parentVerticalTab$n" class="VerticalTab">
    <div style="text-align:left;margin-bottom:10px;">
        <input class="iput" placeholder="${\$self->{labels}{search_placeholder}}"
            oninput="search(this.value,'#resp-vtabs-list$n')">
    </div>
    <ul id="resp-vtabs-list$n" class="resp-tabs-list hor_$n">
$names_li
    </ul>
    <div id="resp-vtabs-container$n" class="resp-tabs-container hor_$n">
$images_div
    </div>
    $title_html
</div>
<br />
HTML
}

sub _render_image_matrix {
    my ($self, $node) = @_;

    my $files    = $node->get('files')    || [];
    my $rownames = $node->get('rownames') || [];
    my $colnames = $node->get('colnames') || [];
    my $caption  = $node->get('caption')  || '';
    my $note     = $node->get('note')     || '';
    my $number   = $node->get('number')   || '';
    my $help     = $node->get('help');
    my $src      = $self->_src_attr();
    my $help_icon = $self->_help_icon($help);

    my $ncol = @$colnames;

    my @child_tabs;
    for my $ci (0 .. $ncol - 1) {
        my $subfiles = $files->[$ci] || [];

        $self->{_child_vtabs_cnt}++;
        my $cn = $self->{_child_vtabs_cnt};

        my $names_li = join "\n", map { "<li>$_</li>" } @$rownames;

        my $images_div = '';
        unless ($self->{mode} eq 'lazy') {
            $images_div = join "\n", map {
                my $f = _norm_img_path($_);
                qq(        <div><a href="$f" target="_blank"><img $src="$f" /></a></div>)
            } @$subfiles;
        }

        push @child_tabs, <<HTML;
<div id="ChildVerticalTab$cn" class="VerticalTab">
    <div style="text-align:left;margin-bottom:10px;">
        <input class="iput" placeholder="${\$self->{labels}{search_placeholder}}"
            oninput="search(this.value,'#child-vtabs-list$cn')">
    </div>
    <ul id="child-vtabs-list$cn" class="resp-tabs-list ver_$cn">
$names_li
    </ul>
    <div id="child-vtabs-container$cn" class="resp-tabs-container ver_$cn">
$images_div
    </div>
</div>
<br />
HTML
    }

    my $col_li = join "\n", map { "<li>$_</li>" } @$colnames;
    my $inner  = join '', map { "<div>$_</div>" } @child_tabs;

    $self->{_htabs_cnt}++;
    my $hn = $self->{_htabs_cnt};

    # Resource: register for lazy loading (horizontal outer + child vertical inner)
    if ($self->{resource} && $self->{mode} eq 'lazy') {
        for my $ci (0 .. $ncol - 1) {
            my $subfiles = $files->[$ci] || [];
            # child_vtabs_cnt was incremented in the loop above, compute the ID
            my $cn = $self->{_child_vtabs_cnt} - $ncol + $ci + 1;
            $self->{resource}->add_child_vtab_images($cn, $subfiles);
        }
    }

    my $title_html = _img_title_block($number, $caption, $note, $help_icon);

    return <<HTML;
<div id="parentHorizontalTab$hn" class="HorizontalTab">
    <ul id="resp-htabs-list$hn" class="resp-tabs-list hor_$hn">
$col_li
    </ul>
    <div id="resp-htabs-container$hn" class="resp-tabs-container hor_$hn">
$inner
    </div>
    $title_html
</div>
<br />
HTML
}

sub _render_plot_grid {
    my ($self, $node) = @_;

    my $files   = $node->get('files')  || [];
    my $ncol    = $node->get('ncol');
    my $nrow    = $node->get('nrow');
    my $byrow   = $node->get('byrow');
    $byrow = 1 unless defined $byrow;
    my $caption = $node->get('caption') || '';
    my $number  = $node->get('number')  || '';
    my $src     = $self->_src_attr();

    # 自动计算行列
    my $nfiles = @$files;
    if (!defined $ncol && !defined $nrow) {
        $ncol = ceil(sqrt($nfiles));
        $nrow = ceil($nfiles / $ncol);
    } elsif (defined $ncol) {
        $nrow = ceil($nfiles / $ncol);
    } else {
        $ncol = ceil($nfiles / $nrow);
    }
    $ncol ||= 1;
    $nrow ||= 1;

    my $out = "<div><table class='pic_table'><tbody>";
    my @cols;
    if ($byrow) {
        my $max_col = $nfiles < $ncol ? $nfiles : $ncol;
        my @remaining = @$files;
        my $rows_left = $nrow;
        while (@remaining && $rows_left--) {
            my @row_files = splice @remaining, 0, $max_col;
            push @row_files, ('') x ($max_col - @row_files);
            my $cells = join '', map {
                my $f = _norm_img_path($_);
                $f ? qq(<td><a href="$f" target="_blank"><img $src="$f"/></a></td>)
                   : '<td></td>';
            } @row_files;
            $out .= "<tr>$cells</tr>";
        }
    } else {
        # 按列排列
        my $max_row = $nfiles < $nrow ? $nfiles : $nrow;
        my @remaining = @$files;
        while (@remaining && $ncol--) {
            my @col_files = splice @remaining, 0, $max_row;
            push @col_files, ('') x ($max_row - @col_files);
            push @cols, \@col_files;
        }
        for my $r (0 .. $max_row - 1) {
            my $cells = join '', map {
                my $f = _norm_img_path($_->[$r]);
                $f ? qq(<td><a href="$f" target="_blank"><img $src="$f"/></a></td>)
                   : '<td></td>';
            } @cols;
            $out .= "<tr>$cells</tr>";
        }
    }

    if ($caption) {
        my $colspan = $byrow
            ? ($nfiles < $ncol ? $nfiles : $ncol)
            : scalar @cols;
        $out .= "<tr><td colspan='$colspan' class='img_title'>$number $caption</td></tr>";
    }
    $out .= "</tbody></table><p></p></div>";

    return $out;
}

# 图片标题块（用于 ImageGrid / ImagePairGrid / ImageMatrix）
sub _img_title_block {
    my ($number, $caption, $note, $help_icon) = @_;

    $number //= '';
    my $line = '';
    $line .= qq(<p class="img_title">$number $caption$help_icon</p>) if $caption;
    $line .= qq(<p class="img_note">$note</p>) if $note;

    return $line ? "<div>$line<br /><br /></div>" : '';
}

#===============================================================================
#  Type renderers — 表格节点
#===============================================================================

sub _render_table {
    my ($self, $node) = @_;

    my $file      = $node->get('file');
    my $matrix    = $node->get('matrix');
    my $caption   = $node->get('caption');
    my $header    = $node->get('header');
    $header = 1 unless defined $header;
    my $top       = $node->get('top')       || 10;
    my $skip      = $node->get('skip')      || 0;
    my $max_chars = $node->get('max_chars');
    my $omits     = $node->get('omits');
    my $force     = $node->get('force');
    my $class     = $node->get('class')     || 'func_table';
    my $width     = $node->get('width')     || '100%';
    my $number    = $node->get('number');
    my $help      = $node->get('help');
    my $no_order  = $node->get('no_order');

    my $help_icon = $self->_help_icon($help);

    # 构建 caption
    my $cap_html = '';
    unless ($no_order) {
        my $cap_text = $caption || '';
        $cap_html = qq(<caption>$number $cap_text$help_icon</caption>) if $number;
    }

    # 获取数据行
    my @rows;
    if ($matrix && ref $matrix eq 'ARRAY') {
        @rows = @$matrix;
    } elsif ($file && -e $file) {
        open my $fh, '<', $file or stop("Cannot open $file: $!");
        # skip lines
        for (1 .. $skip) { <$fh> }
        while (<$fh>) {
            chomp;
            next if /^#/;
            my @vals = split /\t/;
            chomp $vals[-1];
            push @rows, \@vals;
        }
        close $fh;
    } else {
        my $reason = $file
            ? "data file not found: $file"
            : "neither -file nor -matrix provided";
        time_log("WARNING: Table skipped ($reason)");
        return "<p>[Table: no data source ($reason)]</p>\n";
    }

    # skip from data
    splice @rows, 0, $skip if $skip && !$file;

    # 截取 top
    my $has_header = $header && @rows > 0;
    my $header_row = $has_header ? shift @rows : undef;

    @rows = splice @rows, 0, $top if @rows > $top;

    # 构建 HTML
    my $tab = '';

    if ($has_header && $header_row) {
        my @vals = _omits_apply($omits, @$header_row);
        my $cells = join '', map {
            _td_or_th('th', $_, $max_chars)
        } @vals;
        $tab .= "<thead><tr>$cells</tr></thead>\n";
    }

    $tab .= "<tbody>\n";
    my $ncol = 0;
    foreach my $row (@rows) {
        my @vals = _omits_apply($omits, @$row);
        $ncol = scalar @vals unless $ncol;

        if ($force && $ncol != scalar @vals) {
            stop("Column count mismatch in $file at row");
        }

        my $cells = join '', map {
            _td_or_th('td', $_, $max_chars)
        } @vals;
        $tab .= "<tr>$cells</tr>\n";
    }
    $tab .= "</tbody>\n";

    return <<HTML;
<table class="$class nowrap" width="$width">
    $cap_html
    $tab
</table>
<br />
HTML
}

sub _render_table_group {
    my ($self, $node) = @_;

    my $files       = $node->get('files')       || [];
    my $names       = $node->get('names')       || [];
    my $orientation = $node->get('orientation') || 'horizontal';
    my $caption     = $node->get('caption')     || '';
    my $note        = $node->get('note')        || '';
    my $number      = $node->get('number');
    my $help        = $node->get('help');
    my $help_icon   = $self->_help_icon($help);

    # 为每个文件构造一个临时 Table 节点并渲染
    my $child_opts = {
        map { $_ => $node->get($_) }
        grep { defined $node->get($_) }
        qw(header top max_chars omits force class width no_order)
    };

    my @tabs_div;
    for my $i (0 .. $#$files) {
        require EulaReport::Node::Table;
        my $tn = EulaReport::Node::Table->new(
            file    => $files->[$i],
            %$child_opts,
        );
        # 表格自身不编号（组已编号），去掉 number
        $tn->set(number => undef);
        push @tabs_div, $self->_render_table($tn);
    }

    return $self->_build_tabs(
        $orientation,
        \@tabs_div,
        $names,
        $number,
        $caption,
        $note,
        $help_icon,
    );
}

#===============================================================================
#  Type renderers — 文本/文件节点
#===============================================================================

sub _render_description {
    my ($self, $node) = @_;

    my $text  = $node->get('text')  || '';
    my $pre   = $node->get('pre');
    my $class = $node->get('class');
    my $help  = $node->get('help');
    my $id    = $node->get('id');

    my $help_icon = $self->_help_icon($help);
    my $attrs     = _attrs(-class => $class, -id => $id);
    my $body      = $pre ? "<pre>$text</pre>" : $text;

    return qq(<p $attrs>$body$help_icon</p>\n);
}

sub _render_file_list {
    my ($self, $node) = @_;

    my $files        = $node->get('files')        || [];
    my $descriptions = $node->get('descriptions') || [];
    my $short_dir    = $node->get('short_dir');
    my $class        = $node->get('class');

    my $attrs = _attrs(-class => $class);

    my @lies;
    for my $i (0 .. $#$files) {
        my $fname = $files->[$i];
        my $display = $short_dir
            ? File::Basename::basename($fname)
            : $fname;
        $display =~ s/^\.\.//;
        my $desc = $descriptions->[$i] || '';
        push @lies, qq(<li>$desc: <a href="$fname" target="_blank">$display</a></li>);
    }
    my $li = join "\n", @lies;

    return <<HTML;
<ul $attrs>
$li
</ul>
HTML
}

#===============================================================================
#  Type renderers — 结构节点
#===============================================================================

sub _render_tab_group {
    my ($self, $node) = @_;

    my $names       = $node->get('names')       || [];
    my $orientation = $node->get('orientation') || 'vertical';
    my $caption     = $node->get('caption')     || '';
    my $note        = $node->get('note')        || '';
    my $number      = $node->get('number');
    my $help        = $node->get('help');
    my $help_icon   = $self->_help_icon($help);

    # 渲染子节点作为各 tab 的内容
    my @children_html;
    if (!$node->is_leaf) {
        @children_html = map { $self->render($_) } $node->children;
    }

    # 确保 children 数量与 names 匹配
    while (@children_html < @$names) {
        push @children_html, '';
    }

    return $self->_build_tabs(
        $orientation,
        \@children_html,
        $names,
        $number,
        $caption,
        $note,
        $help_icon,
    );
}

sub _render_page_break {
    my ($self, $node) = @_;

    my $header = $self->_company_header();
    return qq(<div style="page-break-after:always;"></div>\n$header);
}

#===============================================================================
#  内部：构建标签页容器 HTML
#===============================================================================

sub _build_tabs {
    my ($self, $orientation, $contents, $names, $number, $caption, $note, $help_icon) = @_;

    my $names_li = join "\n", map { "<li>$_</li>" } @$names;
    my $inner    = join "\n", map { "<div>$_</div>" } @$contents;

    my $title_html = _img_title_block($number, $caption, $note, $help_icon);

    if ($orientation eq 'horizontal') {
        $self->{_htabs_cnt}++;
        my $n = $self->{_htabs_cnt};
        return <<HTML;
<div id="parentHorizontalTab$n" class="HorizontalTab">
    <ul id="resp-htabs-list$n" class="resp-tabs-list hor_$n">
$names_li
    </ul>
    <div id="resp-htabs-container$n" class="resp-tabs-container hor_$n">
$inner
    </div>
    $title_html
</div>
<br />
HTML
    } elsif ($orientation eq 'child_vertical') {
        $self->{_child_vtabs_cnt}++;
        my $n = $self->{_child_vtabs_cnt};
        return <<HTML;
<div id="ChildVerticalTab$n" class="VerticalTab">
    <div style="text-align:left;margin-bottom:10px;">
        <input class="iput" placeholder="${\$self->{labels}{search_placeholder}}"
            oninput="search(this.value,'#child-vtabs-list$n')">
    </div>
    <ul id="child-vtabs-list$n" class="resp-tabs-list ver_$n">
$names_li
    </ul>
    <div id="child-vtabs-container$n" class="resp-tabs-container ver_$n">
$inner
    </div>
    $title_html
</div>
<br />
HTML
    } else {
        # vertical (default)
        $self->{_vtabs_cnt}++;
        my $n = $self->{_vtabs_cnt};
        return <<HTML;
<div id="parentVerticalTab$n" class="VerticalTab">
    <div style="text-align:left;margin-bottom:10px;">
        <input class="iput" placeholder="${\$self->{labels}{search_placeholder}}"
            oninput="search(this.value,'#resp-vtabs-list$n')">
    </div>
    <ul id="resp-vtabs-list$n" class="resp-tabs-list hor_$n">
$names_li
    </ul>
    <div id="resp-vtabs-container$n" class="resp-tabs-container hor_$n">
$inner
    </div>
    $title_html
</div>
<br />
HTML
    }
}

#===============================================================================
#  内部：omits 列过滤（对齐旧 GDHR 行为）
#===============================================================================

sub _omits_apply {
    my ($omits_spec, @values) = @_;
    return @values unless $omits_spec;

    my @ranges;
    foreach my $part (split /,/, $omits_spec) {
        if ($part =~ /^(\d+)\s*[:-]\s*(\d+)$/) {
            push @ranges, [$1, $2];
        } elsif ($part =~ /^\d+$/) {
            push @ranges, [$part, $part];
        }
    }

    foreach my $r (sort { $b->[0] <=> $a->[0] } @ranges) {
        my ($s, $e) = @$r;
        my $len = $e - $s + 1;
        splice @values, $s - 1, $len, ('...');
    }
    return @values;
}

#===============================================================================
#  内部：生成 <th> 或 <td>
#===============================================================================

sub _td_or_th {
    my ($tag, $text, $max_chars) = @_;

    if ($max_chars && length($text) - 4 > $max_chars) {
        return qq(<$tag class="abbrTab" data=$max_chars>$text</$tag>);
    }
    return "<$tag>$text</$tag>";
}

#===============================================================================
#  容器计数器访问器（供 Writer 层生成 JS 初始化代码）
#===============================================================================

sub vtabs_cnt       { shift->{_vtabs_cnt} }
sub htabs_cnt       { shift->{_htabs_cnt} }
sub child_vtabs_cnt { shift->{_child_vtabs_cnt} }

1;

__END__

=encoding utf8

=head1 NAME

EulaReport::Renderer::HTML — 纯 HTML 生成器

=head1 SYNOPSIS

    use EulaReport::Node::Section;
    use EulaReport::Numbering;
    use EulaReport::Renderer::HTML;

    # 构建并编号节点树
    my $section = EulaReport::Node::Section->new(id => "intro");
    $section->add_menu(title => "概述")
            ->add_image(file => "plot.png", caption => "示例图");
    EulaReport::Numbering->new->apply($section);

    # 渲染
    my $renderer = EulaReport::Renderer::HTML->new(
        -mode    => 'inline',        # inline | lazy
        -company => '示例公司',
        -logo    => 'logo.png',
    );
    my $body_html = $renderer->render($section);

=head1 DESCRIPTION

接收已编号的节点树，根据渲染模式生成对应的 HTML 字符串。

=over 4

=item 无副作用

不修改节点数据，不写文件，不访问全局状态。

=item 模式感知

C<inline> 模式下使用 C<< <img src="..."> >>；
C<lazy> 模式下使用 C<< <img data-src="..."> >>。

=item 容器 ID 自动管理

垂直/水平/子标签页的 DOM ID 计数器内聚于渲染器实例，
每次 C<new()> 重置，保证同一报告内 ID 唯一。

=item 与 Resource 协作

传入 C<-resource> 且 C<mode='lazy'> 时，渲染过程中会把图片组注册到
Resource（供其 C<finalize()> 生成 pic.js）。两者的 C<mode> 必须一致，
否则构造时直接报错。

=back

=head1 METHODS

=over 4

=item B<new(%opts)>

构造渲染器。所有参数可选（默认值来自 L<EulaReport::Config>）。

    -company          # 公司简称（banner 标题）
    -company_fullname # 公司全称（章节页眉）
    -url              # 公司网址
    -logo             # 公司 logo 文件名
    -labels           # 标签覆盖（back_to_home / visit_website / search_placeholder）
    -mode             # 'inline' | 'lazy'，默认 'inline'
    -resource         # 可选 Resource 实例（lazy 注册图片；两者 mode 必须一致）

=item B<render($node)>

渲染节点树为 HTML 字符串。C<$node> 为 undef 时返回空串；
未注册的节点类型静默跳过。

=item B<vtabs_cnt()> / B<htabs_cnt()> / B<child_vtabs_cnt()>

容器 ID 计数器 accessor，供 L<EulaReport::Writer> 生成 JS 初始化代码。

=back

=head1 SEE ALSO

L<EulaReport::Node>, L<EulaReport::Numbering>,
L<EulaReport::Resource>（懒加载协作）, L<EulaReport::Config>（默认值来源）
