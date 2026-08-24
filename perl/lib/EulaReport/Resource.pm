package EulaReport::Resource;

use strict;
use warnings;

use File::Basename qw(dirname basename);
use File::Path qw(make_path);
use Eula::Utils::DEBUG qw(stop time_log);
use Eula::Utils::PATH qw(cp_paths);
use EulaReport::Config;

#===============================================================================
#  EulaReport::Resource — 外部资源调度层
#
#  职责：
#    1. 部署静态资源（CSS/JS/图片）到输出目录
#    2. 收集懒加载图片元数据（由 Renderer 在渲染期间回调注册）
#    3. 生成 pic.js（懒加载 JSON + JS 函数调用）
#
#  与 Renderer 的协作：
#    Renderer 构造时接收可选的 -resource 参数。
#    当 mode='lazy' 且存在 resource 时，Renderer 会在渲染
#    ImageGrid / ImagePairGrid / ImageMatrix 等节点时调用
#    Resource 的注册方法，Resource 收集所有图片信息。
#    渲染完成后调用 finalize() 写入 pic.js。
#===============================================================================

#---------------------------------------------------------------------------
#  new(%opts)
#
#    -outdir          => './report'      # 输出根目录
#    -src_root        => 'conf/src'      # 静态资源源目录（默认 EulaReport/src/）
#    -mode            => 'inline'        # 'inline' | 'lazy'
#    -extra_css_dir   => '...'           # 额外 CSS 素材目录（公司定制，覆盖默认）
#    -extra_image_dir => '...'           # 额外图片素材目录（公司 logo 等，覆盖默认）
#---------------------------------------------------------------------------
sub new {
    my ($class, %opts) = @_;

    stop("-outdir is required for Resource") unless $opts{-outdir};

    my $self = bless {
        outdir   => $opts{-outdir},
        src_root => $opts{-src_root} || _default_src_root(),
        mode     => $opts{-mode}     || EulaReport::Config->default_mode(),

        # 公司定制素材路径
        extra_css_dir   => $opts{-extra_css_dir},
        extra_image_dir => $opts{-extra_image_dir},

        # 懒加载数据收集（由 Renderer 在渲染期间回调注册）
        _lazy => {
            json     => {},   # 容器键 → 图片数据（finalize 时序列化为 pic.js）
            has_data => 0,    # 是否已注册数据
        },
    }, $class;

    # 确保输出目录存在
    make_path($self->{outdir}) unless -d $self->{outdir};

    return $self;
}

#---------------------------------------------------------------------------
#  deploy()
#
#  复制静态资源（CSS/JS/图片）到输出目录下的 src/ 子目录。
#  部署顺序：
#    1. 模块默认资源（EulaReport/src/）
#    2. 公司定制 CSS（extra_css_dir → src/css/，覆盖同名文件）
#    3. 公司定制图片（extra_image_dir → src/image/，覆盖同名文件）
#---------------------------------------------------------------------------
sub deploy {
    my $self = shift;

    my $outdir   = $self->{outdir};
    my $src_root = $self->{src_root};

    my $dst = "$outdir/src";
    make_path($dst) unless -d $dst;

    # 1. 部署模块默认资源
    if (-d $src_root) {
        cp_paths($src_root, $dst);
        time_log("Static resources deployed to $dst");
    } else {
        time_log("WARNING: src_root [$src_root] not found, skipping static deploy");
    }

    # 2. 部署公司定制 CSS（覆盖默认）
    if ($self->{extra_css_dir} && -d $self->{extra_css_dir}) {
        my $css_dst = "$dst/css";
        make_path($css_dst) unless -d $css_dst;
        cp_paths($self->{extra_css_dir}, $css_dst);
        time_log("Extra CSS deployed from $self->{extra_css_dir}");
    }

    # 3. 部署公司定制图片（覆盖默认 logo 等）
    if ($self->{extra_image_dir} && -d $self->{extra_image_dir}) {
        my $img_dst = "$dst/image";
        make_path($img_dst) unless -d $img_dst;
        cp_paths($self->{extra_image_dir}, $img_dst);
        time_log("Extra images deployed from $self->{extra_image_dir}");
    }

    return $self;
}

#===============================================================================
#  Lazy-load image registration — 由 Renderer 在渲染期间调用
#===============================================================================

# 垂直标签页图片组（ImageGrid, TabGroup vertical）
sub add_vertab_images {
    my ($self, $container_id, $files) = @_;
    return unless $self->{mode} eq 'lazy';
    $self->{_lazy}{has_data} = 1;

    $self->{_lazy}{json}{"pvcontainer$container_id"} = [@$files];
}

# 子垂直标签页图片组（ImageMatrix 内层）
sub add_child_vtab_images {
    my ($self, $container_id, $files) = @_;
    return unless $self->{mode} eq 'lazy';
    $self->{_lazy}{has_data} = 1;

    $self->{_lazy}{json}{"cvcontainer$container_id"} = [@$files];
}

# 双图标签页（ImagePairGrid）
sub add_tab_pairs {
    my ($self, $container_id, $pairs) = @_;
    return unless $self->{mode} eq 'lazy';
    $self->{_lazy}{has_data} = 1;

    my %tab_data;
    for my $i (0 .. $#$pairs) {
        my $pair = $pairs->[$i];
        $tab_data{"tb$i"} = [
            $pair->[0] || '',   # file1
            $pair->[1] || '',   # desc1
            $pair->[2] || '',   # file2
            $pair->[3] || '',   # desc2
        ];
    }
    $self->{_lazy}{json}{"container$container_id"} = \%tab_data;
}

#===============================================================================
#  finalize() — 渲染完成后调用，写入懒加载相关文件
#===============================================================================

sub finalize {
    my $self = shift;

    if ($self->{mode} eq 'lazy' && $self->{_lazy}{has_data}) {
        $self->_write_pic_js();
    }

    return $self;
}

#---------------------------------------------------------------------------
#  _write_pic_js() — 生成 pic.js
#
#  输出格式（兼容旧 GDHR 的前端 JS）：
#    getPic({
#        "pvcontainer1": ["path1.png", "path2.png"],
#        ...
#    })
#---------------------------------------------------------------------------
sub _write_pic_js {
    my $self = shift;

    my $outdir = $self->{outdir};
    my $js_dir = "$outdir/src/js";
    make_path($js_dir) unless -d $js_dir;

    # 使用 JSON 模块序列化（vendor 中的 JSON.pm）
    require JSON;
    my $json_text = JSON::to_json($self->{_lazy}{json}, { pretty => 1, canonical => 1 });

    my $content = "getPic ($json_text)";

    open my $fh, '>', "$js_dir/pic.js" or stop("Cannot write pic.js: $!");
    print $fh $content;
    close $fh;

    time_log("Lazy-load pic.js written ($js_dir/pic.js)");
}

#---------------------------------------------------------------------------
#  getpic_js() → $js_string
#
#  返回用于 HTML <script> 中内联的 getPic 函数定义代码。
#  供 Writer 层在生成 HTML tail 时使用。
#---------------------------------------------------------------------------
sub getpic_js {
    my $self = shift;
    return '' unless $self->{mode} eq 'lazy' && $self->{_lazy}{has_data};

    my $getpic = $self->_lazy_getpic_calls();
    return <<JS;
        <script src="src/js/lazy_load_pre.js"></script>
        <script type="text/javascript">
            function getPic(res){
                $getpic
            }
        </script>
        <script src="src/js/lazy_load_main.js"></script>
        <script src="src/js/pic.js?callback=getPic"></script>
JS
}

#---------------------------------------------------------------------------
#  _lazy_getpic_calls() → $js_string
#
#  从 _lazy{json} 的容器键前缀推导 JS 调用代码：
#    pvcontainer$n → addParentVerPic(res.pvcontainer$n, $n)
#    cvcontainer$n → addChildVerPic(res.cvcontainer$n, $n)
#    container$n   → addTabPic(res.container$n, $n)
#---------------------------------------------------------------------------
sub _lazy_getpic_calls {
    my $self = shift;

    my @calls;
    for my $key (sort keys %{$self->{_lazy}{json}}) {
        if    ($key =~ /^pvcontainer(\d+)$/) { push @calls, "\t\t\t\taddParentVerPic(res.$key, $1)\n"; }
        elsif ($key =~ /^cvcontainer(\d+)$/) { push @calls, "\t\t\t\taddChildVerPic(res.$key, $1)\n"; }
        elsif ($key =~ /^container(\d+)$/)   { push @calls, "\t\t\t\taddTabPic(res.$key, $1)\n"; }
    }
    return join '', @calls;
}

#===============================================================================
#  Accessors
#===============================================================================

sub outdir   { shift->{outdir} }
sub mode     { shift->{mode} }
sub has_data { shift->{_lazy}{has_data} }

#---------------------------------------------------------------------------
#  _default_src_root() — 推断静态资源源目录
#---------------------------------------------------------------------------
sub _default_src_root {
    my $this_dir = dirname(__FILE__);
    # EulaReport/src/ 是模块自带的静态资源目录（CSS/JS/image）
    my $path = "$this_dir/src";
    return $path if -d $path;
    return '';
}

1;

__END__

=encoding utf8

=head1 NAME

EulaReport::Resource — 外部资源调度层

=head1 SYNOPSIS

    use EulaReport::Resource;

    my $resource = EulaReport::Resource->new(
        -outdir   => './my_report',
        -mode     => 'lazy',
    );

    # 部署静态资源
    $resource->deploy();

    # ... 构建节点树 → 编号 → 渲染（Renderer 会调用 resource 注册图片）

    # 完成：写入 pic.js
    $resource->finalize();

=head1 DESCRIPTION

Resource 负责报告生成过程中的外部资源管理：

=over 4

=item 静态资源部署

将 CSS/JS/图片文件从源目录复制到输出目录的 C<src/> 下。

=item 懒加载图片收集

当 C<mode='lazy'> 时，Renderer 在渲染 ImageGrid / ImagePairGrid /
ImageMatrix 等节点时回调 Resource 的注册方法。
Resource 以 Perl 数据结构收集图片路径和容器 ID。

=item pic.js 生成

C<finalize()> 使用 L<JSON> 模块将收集的图片数据序列化为 C<pic.js>，
兼容旧 GDHR 报告的前端 JS 懒加载机制。

=back

=head1 METHODS

=over 4

=item B<new(%opts)>

构造 Resource 实例。必要参数: C<-outdir>。

    -outdir          => './report'   # 输出根目录（必传，不存在时自动创建）
    -src_root        => 'conf/src'   # 静态资源源目录（默认 EulaReport/src/）
    -mode            => 'inline'     # 'inline' | 'lazy'（默认来自 Config->default_mode）
    -extra_css_dir   => '...'        # 公司定制 CSS（部署到 src/css/，覆盖同名文件）
    -extra_image_dir => '...'        # 公司定制图片（部署到 src/image/，覆盖同名文件）

C<-extra_css_dir> / C<-extra_image_dir> 通常从配置对象传入：
C<< -extra_css_dir => $config->extra_css_dir >>。

=item B<deploy()>

复制静态资源到输出目录 C<src/>。部署顺序：
模块默认资源 → 公司定制 CSS → 公司定制图片。
任一源目录不存在时跳过并输出警告，不报错。

=item B<add_vertab_images($id, \@files)>

注册垂直标签页图片组（ImageGrid / TabGroup vertical）。
B<内部接口>：由 Renderer 在渲染期间回调，用户一般无需直接调用。

=item B<add_child_vtab_images($id, \@files)>

注册子垂直标签页图片组（ImageMatrix 内层）。
B<内部接口>：由 Renderer 在渲染期间回调。

=item B<add_tab_pairs($id, \@pairs)>

注册双图标签页（ImagePairGrid）。C<@pairs> 中每项为 C<[file1, desc1, file2, desc2]>。
B<内部接口>：由 Renderer 在渲染期间回调。

=item B<finalize()>

完成资源处理。仅在 C<mode='lazy'> 且已注册数据时写入 pic.js。

=item B<getpic_js()>

返回内联于 HTML tail 的懒加载 JS 代码段。
C<mode='inline'> 或无数据时返回空字符串。

=item B<outdir()> / B<mode()> / B<has_data()>

accessor：输出目录 / 渲染模式 / 是否已注册懒加载数据。

=back

=head1 SEE ALSO

L<EulaReport::Renderer::HTML>, L<EulaReport::Node>,
L<EulaReport::Config>（默认值来源）
