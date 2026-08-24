package EulaReport::Config;

use strict;
use warnings;

#===============================================================================
#  EulaReport::Config — 统一配置 + 内建语言包
#
#  聚合公司信息、管道类型、语言标签，向各层提供一致的配置源。
#
#  my $config = EulaReport::Config->new(
#      company => { name => 'DemoBio', fullname => '...', url => '...', logo => '...' },
#      pipe    => 'RNA-Seq',
#      locale  => 'en',   # 'en' | 'zh' (default: 'en')
#      labels  => { ... },# optional overrides
#      extra_css_dir   => 'path/to/company/css',   # optional: 公司定制 CSS
#      extra_image_dir => 'path/to/company/image', # optional: 公司定制图片(logo等)
#  );
#
#  $config->company_name          # 'DemoBio'
#  $config->company_fullname      # 'DemoBio Biotechnology Co.'
#  $config->company_url           # 'https://...'
#  $config->company_logo          # 'logo.png'
#  $config->pipe                  # 'RNA-Seq'
#  $config->locale                # 'en'
#
#  # 标签访问
#  $config->label('back_to_home')         # 'Home' (en) / '返回首页' (zh)
#  $config->renderer_labels               # => { back_to_home => ..., visit_website => ... }
#  $config->writer_labels                 # => { report_title => ..., ... }
#===============================================================================

#===============================================================================
#  内建语言包
#===============================================================================

my %LANG_EN = (
    back_to_home       => 'Home',
    visit_website      => 'Visit Website',
    report_title       => 'Analysis Report',
    collapse           => 'Collapse',
    expand             => 'Expand',
    help_document      => 'Help Document',
    table_of_contents  => 'Table of Contents',
    search_placeholder => 'Search...',
    back_to_top        => 'Back to Top',
);

my %LANG_ZH = (
    back_to_home       => '返回首页',
    visit_website      => '访问公司官网',
    report_title       => '结题报告',
    collapse           => '收起',
    expand             => '展开',
    help_document      => '帮助文档',
    table_of_contents  => '目录',
    search_placeholder => '请输入搜索字段...',
    back_to_top        => '返回顶部',
);

my %LANG_PACKS = (
    en => \%LANG_EN,
    zh => \%LANG_ZH,
);

# 各层需要的 label key 子集
my @RENDERER_KEYS = qw(back_to_home visit_website search_placeholder);
my @WRITER_KEYS   = qw(
    back_to_home visit_website report_title
    collapse expand help_document table_of_contents
    search_placeholder back_to_top
);

#===============================================================================
#  类方法：全局默认值（单一来源）
#
#  Renderer / Writer / Resource 的兜底默认值同样从这里获取，
#  避免同一组默认值在多个模块中重复定义。
#===============================================================================

sub default_company {
    return {
        name     => 'Example Corp.',
        fullname => 'Example Corp. Ltd.',
        url      => 'https://www.example.com',
        logo     => 'logo.png',
    };
}

# 返回指定 locale 的默认标签哈希拷贝（默认 en）
sub default_labels {
    my ($class, $locale) = @_;
    my $base = $LANG_PACKS{$locale || 'en'} || \%LANG_EN;
    return +{ %$base };
}

sub default_mode { 'inline' }

#===============================================================================
#  Constructor
#===============================================================================
sub new {
    my ($class, %opts) = @_;

    my $company = $opts{company} || {};
    my $locale  = $opts{locale}  || 'en';
    my $default = $class->default_company();

    # 加载语言包
    my $base_labels = $LANG_PACKS{$locale}
                   || \%LANG_EN;

    # 合并用户覆盖
    my %labels = %$base_labels;
    if ($opts{labels} && ref $opts{labels} eq 'HASH') {
        @labels{keys %{$opts{labels}}} = values %{$opts{labels}};
    }

    bless {
        company => {
            name     => $company->{name}     || $default->{name},
            fullname => $company->{fullname} || ($company->{name} || $default->{name}) . ' Ltd.',
            url      => $company->{url}      || $default->{url},
            logo     => $company->{logo}     || $default->{logo},
        },
        pipe   => $opts{pipe} || '',
        locale => $locale,
        labels => \%labels,
        extra_css_dir   => $opts{extra_css_dir},
        extra_image_dir => $opts{extra_image_dir},
    }, $class;
}

#===============================================================================
#  Accessors — company
#===============================================================================
sub company_name     { shift->{company}{name} }
sub company_fullname { shift->{company}{fullname} }
sub company_url      { shift->{company}{url} }
sub company_logo     { shift->{company}{logo} }

#===============================================================================
#  Accessors — other
#===============================================================================
sub pipe            { shift->{pipe} }
sub locale          { shift->{locale} }
sub extra_css_dir   { shift->{extra_css_dir} }
sub extra_image_dir { shift->{extra_image_dir} }

#===============================================================================
#  label($key)
#===============================================================================
sub label {
    my ($self, $key) = @_;
    return $self->{labels}{$key};
}

#===============================================================================
#  提取各层所需标签
#===============================================================================
sub renderer_labels {
    my $self = shift;
    return +{ map { $_ => $self->{labels}{$_} } @RENDERER_KEYS };
}

sub writer_labels {
    my $self = shift;
    return +{ map { $_ => $self->{labels}{$_} } @WRITER_KEYS };
}

1;

__END__

=encoding utf8

=head1 NAME

EulaReport::Config — 统一配置 + 内建语言包

=head1 SYNOPSIS

    my $config = EulaReport::Config->new(
        company => { name => 'DemoBio', logo => 'demo.png' },
        pipe    => 'RNA-Seq',
        locale  => 'zh',
    );

    $renderer = EulaReport::Renderer::HTML->new(
        -labels  => $config->renderer_labels,
        -mode    => 'inline',
    );

    $writer = EulaReport::Writer->new(
        -labels  => $config->writer_labels,
        -company => $config->company_name,
        -pipe    => $config->pipe,
        -url     => $config->company_url,
    );

=head1 DESCRIPTION

EulaReport::Config 提供统一的配置源，聚合公司信息、分析类型和语言标签。
内建 C<en>（英文，默认）和 C<zh>（中文）两个语言包。

可通过 C<labels> 参数覆盖任意标签，或传入自定义语言包。

=head1 CONSTRUCTOR

=over 4

=item B<new(%opts)>

构造配置实例。所有参数均为可选，未提供的字段使用默认值。

    company         => { name, fullname, url, logo }
                       # 公司信息。fullname 未提供时由 name 派生：
                       #   "<name> Ltd."
    pipe            => 'RNA-Seq'      # 分析类型，默认 ''
    locale          => 'en' | 'zh'    # 语言，默认 'en'，未知值回退英文
    labels          => { ... }        # 标签覆盖（覆盖内建语言包的同名键）
    extra_css_dir   => '...'          # 公司定制 CSS 目录（供 Resource 部署）
    extra_image_dir => '...'          # 公司定制图片目录（供 Resource 部署）

=back

=head1 METHODS

=over 4

=item B<company_name()> / B<company_fullname()> / B<company_url()> / B<company_logo()>

公司信息 accessor。

=item B<pipe()> / B<locale()> / B<extra_css_dir()> / B<extra_image_dir()>

其他字段 accessor。

=item B<label($key)>

按 key 返回当前语言包标签（含用户覆盖）。

=item B<renderer_labels()>

返回 Renderer 层所需标签子集（back_to_home, visit_website, search_placeholder），
可直接作为 C<EulaReport::Renderer::HTML->new(-labels =E<gt> ...)> 的参数。

=item B<writer_labels()>

返回 Writer 层所需标签子集（9 个键，见 L</LABEL KEYS>），
可直接作为 C<EulaReport::Writer->new(-labels =E<gt> ...)> 的参数。

=back

=head1 CLASS METHODS

以下类方法提供全局默认值（单一来源）。Renderer / Writer / Resource
的兜底默认值同样从这里获取，避免默认值在多个模块中重复定义。

=over 4

=item B<default_company()>

返回默认公司信息哈希引用（name / fullname / url / logo）。

=item B<default_labels($locale)>

返回指定 locale 的默认标签哈希拷贝。C<$locale> 默认 C<'en'>，
未知 locale 回退英文。返回值为拷贝，修改它不影响内建语言包。

=item B<default_mode()>

返回默认渲染模式 C<'inline'>。

=back

=head1 LABEL KEYS

    back_to_home       返回首页
    visit_website      访问公司官网
    report_title       报告标题（不含公司名）
    collapse           收起
    expand             展开
    help_document      帮助文档
    table_of_contents  目录
    search_placeholder 搜索输入框占位文字
    back_to_top        返回顶部
