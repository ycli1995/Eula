use strict;
use warnings;
use Test::More;
use FindBin qw($Bin);
use lib "$Bin/../../lib";
use lib "$Bin/../../lib/vendor/lib/perl5";

use File::Temp qw(tempdir);
use EulaReport::Writer;
use EulaReport::Node::Section;
use EulaReport::Numbering;
use EulaReport::Renderer::HTML;
use EulaReport::Resource;

#===============================================================================
#  EulaReport::Writer 单元测试
#
#  覆盖：
#    1. 基本构造 + 属性
#    2. 最简报告生成（无 resource, 无 renderer）
#    3. 完整报告（含 renderer 计数器）
#    4. 懒加载报告（含 resource）
#    5. 自定义文件名
#    6. HTML 结构完整性
#    7. JS 初始化代码中的计数器
#===============================================================================

# Helper: build simple numbered + rendered section
sub build_render {
    my ($tmp, $mode, $with_resource) = @_;
    my $resource;
    if ($with_resource) {
        $resource = EulaReport::Resource->new(-outdir => $tmp, -mode => $mode);
    }

    my $s = EulaReport::Node::Section->new(id => 'test', page_head => 0);
    $s->add_menu(title => 'M')
      ->add_submenu(title => 'SM')
      ->add_image(file => 'a.png', caption => 'A');

    EulaReport::Numbering->new->apply($s);

    my %renderer_opts = (-mode => $mode);
    $renderer_opts{-resource} = $resource if $resource;
    my $renderer = EulaReport::Renderer::HTML->new(%renderer_opts);
    my $body = $renderer->render($s);

    $resource->finalize() if $resource;

    return ($body, $resource, $renderer);
}

#-------------------------------------------------------------------------------
#  1. Construction
#-------------------------------------------------------------------------------
subtest 'construction' => sub {
    my $tmp = tempdir(CLEANUP => 1);
    my $w = EulaReport::Writer->new(-outdir => $tmp);

    isa_ok($w, 'EulaReport::Writer');
    is($w->outdir,  $tmp,       'outdir');
    is($w->name,    'index',    'default name');
    is($w->pipe,    '',         'default pipe');
    is($w->company, 'Example Corp.', 'default company');
};

#-------------------------------------------------------------------------------
#  2. Minimal report (no resource, no renderer)
#-------------------------------------------------------------------------------
subtest 'minimal report' => sub {
    my $tmp = tempdir(CLEANUP => 1);
    my $w = EulaReport::Writer->new(-outdir => $tmp, -company => 'Test');

    my $html = $w->write(-body_html => '<p>Hello</p>');

    ok(-f "$tmp/index.html", 'File created');
    like($html, qr{DOCTYPE HTML}, 'DOCTYPE present');
    like($html, qr{<title>Test Analysis Report</title>}, 'Title');
    like($html, qr{<p>Hello</p>}, 'Body content');
    like($html, qr{</html>}, 'Closing html tag');

    # File content matches
    my $file_content = do { open my $fh, '<', "$tmp/index.html"; local $/; <$fh> };
    is($file_content, $html, 'File content matches returned HTML');
};

#-------------------------------------------------------------------------------
#  3. Full report with renderer counters
#-------------------------------------------------------------------------------
subtest 'full report with renderer' => sub {
    my $tmp = tempdir(CLEANUP => 1);
    my ($body, undef, $renderer) = build_render($tmp, 'inline', 0);

    my $w = EulaReport::Writer->new(-outdir => $tmp, -company => 'Test');
    my $html = $w->write(
        -body_html => $body,
        -renderer  => $renderer,
    );

    like($html, qr{<h3.*1 M</h3>}, 'Menu rendered');
    like($html, qr{<h5.*1\.1 SM</h5>}, 'SubMenu rendered');
    like($html, qr{Fig 1-1-1}, 'Image number');

    # Tab init loops should use zero counters (no grids in this report)
    like($html, qr{for \(var i = 1; i <= 0; i\+\+\)}, 'Vtabs init with count 0');
    like($html, qr{for \(var i = 1; i <= 0; i\+\+\)}, 'Htabs init with count 0');
};

#-------------------------------------------------------------------------------
#  4. Report with tab containers (non-zero counters)
#-------------------------------------------------------------------------------
subtest 'report with tab containers' => sub {
    my $tmp = tempdir(CLEANUP => 1);
    my $resource = EulaReport::Resource->new(-outdir => $tmp, -mode => 'inline');

    my $s = EulaReport::Node::Section->new(id => 'test', page_head => 0);
    $s->add_menu(title => 'M');
    my ($m) = $s->children;
    $m->add_image_grid(files => ['a.png','b.png'], names => ['A','B']);
    $m->add_image_grid(files => ['c.png','d.png'], names => ['C','D']);

    EulaReport::Numbering->new->apply($s);

    my $renderer = EulaReport::Renderer::HTML->new(
        -mode     => 'inline',
        -resource => $resource,
    );
    my $body = $renderer->render($s);
    $resource->finalize();

    my $w = EulaReport::Writer->new(-outdir => $tmp, -company => 'Test');
    my $html = $w->write(
        -body_html => $body,
        -resource  => $resource,
        -renderer  => $renderer,
    );

    # Vtabs init should use vtabs_cnt=2 (two image grids)
    like($html, qr{for \(var i = 1; i <= 2; i\+\+\)}, 'Vtabs init loop with count 2');

    # Second grid exists
    like($html, qr{parentVerticalTab2}, 'Second vertical tab container');
};

#-------------------------------------------------------------------------------
#  5. Custom filename
#-------------------------------------------------------------------------------
subtest 'custom filename' => sub {
    my $tmp = tempdir(CLEANUP => 1);
    my $w = EulaReport::Writer->new(-outdir => $tmp, -name => 'myreport');

    $w->write(-body_html => '<p>X</p>');

    ok(-f "$tmp/myreport.html", 'Custom filename used');
    ok(!-f "$tmp/index.html", 'Default filename not created');
};

#-------------------------------------------------------------------------------
#  6. Pipe type in banner
#-------------------------------------------------------------------------------
subtest 'pipe type in banner' => sub {
    my $tmp = tempdir(CLEANUP => 1);
    my $w = EulaReport::Writer->new(
        -outdir => $tmp,
        -pipe   => 'RNA-Seq',
    );

    my $html = $w->write(-body_html => '');

    like($html, qr{<span> RNA-Seq </span>}, 'Pipe type in banner');
};

#-------------------------------------------------------------------------------
#  7. Lazy load integration
#-------------------------------------------------------------------------------
subtest 'lazy load integration' => sub {
    my $tmp = tempdir(CLEANUP => 1);
    my $resource = EulaReport::Resource->new(-outdir => $tmp, -mode => 'lazy');

    my $s = EulaReport::Node::Section->new(id => 'test', page_head => 0);
    $s->add_menu(title => 'M')
      ->add_image_grid(files => ['a.png'], names => ['A']);  # grid triggers resource collection

    EulaReport::Numbering->new->apply($s);

    my $renderer = EulaReport::Renderer::HTML->new(
        -mode     => 'lazy',
        -resource => $resource,
    );
    my $body = $renderer->render($s);
    $resource->finalize();

    my $w = EulaReport::Writer->new(-outdir => $tmp);
    my $html = $w->write(
        -body_html => $body,
        -resource  => $resource,
        -renderer  => $renderer,
    );

    like($html, qr{lazy_load_pre\.js}, 'Lazy pre script');
    like($html, qr{lazy_load_main\.js}, 'Lazy main script');
    like($html, qr{pic\.js\?callback}, 'pic.js callback');
};

#-------------------------------------------------------------------------------
#  8. HTML structure completeness
#-------------------------------------------------------------------------------
subtest 'HTML structure' => sub {
    my $tmp = tempdir(CLEANUP => 1);
    my $w = EulaReport::Writer->new(-outdir => $tmp);
    my $html = $w->write(-body_html => '<p>Body</p>');

    # Structural components
    like($html, qr{<html>},                           'html open');
    like($html, qr{</html>},                          'html close');
    like($html, qr{<head>},                           'head open');
    like($html, qr{</head>},                          'head close');
    like($html, qr{<body>},                           'body open');
    like($html, qr{</body>},                          'body close');
    like($html, qr{<meta.*charset=utf-8},             'UTF-8 meta');
    like($html, qr{header_banner},                    'Banner div');
    like($html, qr{report_body},                      'Report body container');
    like($html, qr{toggleNav},                        'Toggle nav');

    # JS initialization functions
    like($html, qr{function search},                  'Search function');
    like($html, qr{function messshow},                'Messshow function');
    like($html, qr{function topclose},                'Topclose function');
    like($html, qr{DataTable},                        'DataTable init');
    like($html, qr{\.jumpto\(},                       'Jumpto init');
};

#-------------------------------------------------------------------------------
#  9. Non-lazy mode does not inject lazy JS
#-------------------------------------------------------------------------------
subtest 'non-lazy mode skips lazy JS' => sub {
    my $tmp = tempdir(CLEANUP => 1);
    my ($body, undef, $renderer) = build_render($tmp, 'inline', 0);

    my $w = EulaReport::Writer->new(-outdir => $tmp);
    my $html = $w->write(
        -body_html => $body,
        -renderer  => $renderer,
    );

    unlike($html, qr{lazy_load_pre\.js},  'No lazy pre script');
    unlike($html, qr{pic\.js\?callback},  'No pic.js callback');
};

#-------------------------------------------------------------------------------
# 10. Resource without data does not inject lazy JS
#-------------------------------------------------------------------------------
subtest 'resource without data skips lazy JS' => sub {
    my $tmp = tempdir(CLEANUP => 1);
    my $resource = EulaReport::Resource->new(-outdir => $tmp, -mode => 'lazy');
    # Don't register any images

    my $s = EulaReport::Node::Section->new(id => 't', page_head => 0);
    $s->add_menu(title => 'M')->add_description(text => 'Hello');
    EulaReport::Numbering->new->apply($s);

    my $renderer = EulaReport::Renderer::HTML->new(-mode => 'lazy');
    my $body = $renderer->render($s);

    my $w = EulaReport::Writer->new(-outdir => $tmp);
    my $html = $w->write(
        -body_html => $body,
        -resource  => $resource,
        -renderer  => $renderer,
    );

    unlike($html, qr{lazy_load_pre\.js}, 'No lazy JS when resource has no data');
};

done_testing();
