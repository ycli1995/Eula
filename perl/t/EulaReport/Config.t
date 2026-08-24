use strict;
use warnings;
use Test::More;
use FindBin qw($Bin);
use lib "$Bin/../../lib";
use lib "$Bin/../../lib/vendor/lib/perl5";

use EulaReport::Config;

#===============================================================================
#  EulaReport::Config 单元测试
#
#  覆盖：
#    1. 默认构造（公司信息 / pipe / locale / 素材目录）
#    2. 自定义 company 与 fullname 派生规则
#    3. 语言包（en / zh / 未知回退英文）
#    4. labels 覆盖（含非法类型防御）
#    5. label / renderer_labels / writer_labels 键集
#    6. 类方法 default_company / default_labels / default_mode（单一来源）
#===============================================================================

subtest 'default construction' => sub {
    my $c = EulaReport::Config->new();

    isa_ok($c, 'EulaReport::Config');
    is($c->company_name,     'Example Corp.', 'default company name');
    is($c->company_fullname, 'Example Corp. Ltd.', 'default fullname');
    is($c->company_url,      'https://www.example.com', 'default url');
    is($c->company_logo,     'logo.png', 'default logo');
    is($c->pipe,             '', 'default pipe empty');
    is($c->locale,           'en', 'default locale en');
    is($c->extra_css_dir,    undef, 'extra_css_dir default undef');
    is($c->extra_image_dir,  undef, 'extra_image_dir default undef');
};

subtest 'custom company fields' => sub {
    my $c = EulaReport::Config->new(
        company => {
            name     => 'DemoBio',
            fullname => 'DemoBio Biotechnology Co.',
            url      => 'https://demo.example.com',
            logo     => 'demo_logo.png',
        },
    );

    is($c->company_name,     'DemoBio', 'custom name');
    is($c->company_fullname, 'DemoBio Biotechnology Co.', 'custom fullname');
    is($c->company_url,      'https://demo.example.com', 'custom url');
    is($c->company_logo,     'demo_logo.png', 'custom logo');
};

subtest 'fullname derived from name when omitted' => sub {
    my $c = EulaReport::Config->new(company => { name => 'Acme' });
    is($c->company_fullname, 'Acme Ltd.', 'fullname derived from name');
};

subtest 'pipe and locale passthrough' => sub {
    my $c = EulaReport::Config->new(pipe => 'RNA-Seq', locale => 'zh');
    is($c->pipe,   'RNA-Seq', 'pipe passthrough');
    is($c->locale, 'zh', 'locale passthrough');
};

subtest 'english language pack' => sub {
    my $c = EulaReport::Config->new(locale => 'en');
    is($c->label('back_to_home'),       'Home', 'en back_to_home');
    is($c->label('visit_website'),      'Visit Website', 'en visit_website');
    is($c->label('report_title'),       'Analysis Report', 'en report_title');
    is($c->label('search_placeholder'), 'Search...', 'en search_placeholder');
};

subtest 'chinese language pack' => sub {
    my $c = EulaReport::Config->new(locale => 'zh');
    is($c->label('back_to_home'),  '返回首页', 'zh back_to_home');
    is($c->label('visit_website'), '访问公司官网', 'zh visit_website');
    is($c->label('report_title'),  '结题报告', 'zh report_title');
    is($c->label('back_to_top'),   '返回顶部', 'zh back_to_top');
};

subtest 'unknown locale falls back to english' => sub {
    my $c = EulaReport::Config->new(locale => 'fr');
    is($c->locale, 'fr', 'locale value preserved');
    is($c->label('back_to_home'), 'Home', 'unknown locale uses en labels');
};

subtest 'labels override individual keys' => sub {
    my $c = EulaReport::Config->new(
        locale => 'en',
        labels => { report_title => 'Custom Report' },
    );
    is($c->label('report_title'), 'Custom Report', 'overridden key');
    is($c->label('back_to_home'), 'Home', 'non-overridden key keeps default');
};

subtest 'labels non-hash ignored safely' => sub {
    my $c = EulaReport::Config->new(labels => 'not a hash');
    is($c->label('back_to_home'), 'Home', 'non-hash labels ignored');
};

subtest 'renderer_labels key set' => sub {
    my $c = EulaReport::Config->new(locale => 'en');
    my $labels = $c->renderer_labels();

    is_deeply(
        [ sort keys %$labels ],
        [ qw(back_to_home search_placeholder visit_website) ],
        'renderer_labels has exactly 3 keys',
    );
    is($labels->{back_to_home}, 'Home', 'renderer label value');
};

subtest 'writer_labels key set' => sub {
    my $c = EulaReport::Config->new(locale => 'en');
    my $labels = $c->writer_labels();

    is_deeply(
        [ sort keys %$labels ],
        [ sort qw(back_to_home visit_website report_title collapse expand
                  help_document table_of_contents search_placeholder back_to_top) ],
        'writer_labels has exactly 9 keys',
    );
    is($labels->{report_title}, 'Analysis Report', 'writer label value');
};

subtest 'class method default_company matches constructor defaults' => sub {
    my $d = EulaReport::Config->default_company();
    my $c = EulaReport::Config->new();

    is($d->{name},     $c->company_name,     'name consistent');
    is($d->{fullname}, $c->company_fullname, 'fullname consistent');
    is($d->{url},      $c->company_url,      'url consistent');
    is($d->{logo},     $c->company_logo,     'logo consistent');
};

subtest 'class method default_labels locale variants and copy semantics' => sub {
    my $en = EulaReport::Config->default_labels();
    is($en->{back_to_home}, 'Home', 'default locale is en');

    my $zh = EulaReport::Config->default_labels('zh');
    is($zh->{back_to_home}, '返回首页', 'zh labels');

    my $fr = EulaReport::Config->default_labels('fr');
    is($fr->{back_to_home}, 'Home', 'unknown locale falls back to en');

    # 拷贝语义：修改返回的哈希不影响内建语言包
    $en->{back_to_home} = 'MUTATED';
    my $fresh = EulaReport::Config->default_labels();
    is($fresh->{back_to_home}, 'Home', 'returned hash is a copy');
};

subtest 'class method default_mode' => sub {
    is(EulaReport::Config->default_mode(), 'inline', 'default mode inline');
};

subtest 'extra dirs passthrough' => sub {
    my $c = EulaReport::Config->new(
        extra_css_dir   => '/css',
        extra_image_dir => '/img',
    );
    is($c->extra_css_dir,   '/css', 'extra_css_dir');
    is($c->extra_image_dir, '/img',  'extra_image_dir');
};

done_testing;
