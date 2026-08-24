use strict;
use warnings;
use Test::More;
use FindBin qw($Bin);
use lib "$Bin/../../lib";
use lib "$Bin/../../lib/vendor/lib/perl5";

use File::Temp qw(tempdir);
use EulaReport::Resource;
use EulaReport::Node::Section;
use EulaReport::Numbering;
use EulaReport::Renderer::HTML;

#===============================================================================
#  EulaReport::Resource 单元测试
#
#  覆盖：
#    1. 构造 + 基本属性（含默认 mode、-outdir 必传）
#    2. 目录创建
#    3. 懒加载图片注册（vertab / child_vtab / tab_pairs）
#    4. pic.js 生成（JSON 格式正确性）
#    5. getpic_js 内联代码
#    6. inline 模式不收集数据
#    7. Renderer 集成（端到端）
#    8. deploy（默认/自定义 src_root、公司定制 CSS/图片、缺失跳过）
#===============================================================================

#-------------------------------------------------------------------------------
#  1. Construction
#-------------------------------------------------------------------------------
subtest 'construction and basic properties' => sub {
    my $tmp = tempdir(CLEANUP => 1);
    my $r = EulaReport::Resource->new(-outdir => $tmp, -mode => 'inline');

    isa_ok($r, 'EulaReport::Resource');
    is($r->outdir,   $tmp,     'outdir set');
    is($r->mode,     'inline', 'mode set');
    is($r->has_data, 0,        'no data initially');

    # Directory created
    ok(-d $tmp, 'Output directory created');
};

#-------------------------------------------------------------------------------
#  2. Inline mode ignores image registration
#-------------------------------------------------------------------------------
subtest 'inline mode ignores registration' => sub {
    my $tmp = tempdir(CLEANUP => 1);
    my $r = EulaReport::Resource->new(-outdir => $tmp, -mode => 'inline');

    $r->add_vertab_images(1, ['a.png']);
    $r->add_child_vtab_images(1, ['c.png']);
    $r->add_tab_pairs(1, [['a.png', '', 'b.png', '']]);

    $r->finalize();

    is($r->has_data, 0, 'No data collected in inline mode');
    ok(!-f "$tmp/src/js/pic.js", 'No pic.js written in inline mode');
};

#-------------------------------------------------------------------------------
#  3. Lazy mode image registration
#-------------------------------------------------------------------------------
subtest 'lazy mode vertical tab image registration' => sub {
    my $tmp = tempdir(CLEANUP => 1);
    my $r = EulaReport::Resource->new(-outdir => $tmp, -mode => 'lazy');

    $r->add_vertab_images(1, ['a.png', 'b.png']);
    is($r->has_data, 1, 'has_data set after registration');

    $r->finalize();

    my $pic = "$tmp/src/js/pic.js";
    ok(-f $pic, 'pic.js created');
    my $content = do { open my $fh, '<', $pic; local $/; <$fh> };
    like($content, qr/getPic/,      'Wrapped in getPic()');
    like($content, qr/pvcontainer1/, 'Container key present');
    like($content, qr/"a\.png"/,     'First image');
    like($content, qr/"b\.png"/,     'Second image');
};

subtest 'lazy mode child vertical tab registration' => sub {
    my $tmp = tempdir(CLEANUP => 1);
    my $r = EulaReport::Resource->new(-outdir => $tmp, -mode => 'lazy');

    $r->add_child_vtab_images(3, ['c1.png']);
    $r->finalize();

    my $content = do { open my $fh, '<', "$tmp/src/js/pic.js"; local $/; <$fh> };
    like($content, qr/cvcontainer3/, 'Child vertical container key');
};

subtest 'lazy mode tab pairs registration' => sub {
    my $tmp = tempdir(CLEANUP => 1);
    my $r = EulaReport::Resource->new(-outdir => $tmp, -mode => 'lazy');

    $r->add_tab_pairs(1, [
        ['a1.png', 'Desc1', 'a2.png', 'Desc2'],
        ['b1.png', '',       'b2.png', ''],
    ]);
    $r->finalize();

    my $content = do { open my $fh, '<', "$tmp/src/js/pic.js"; local $/; <$fh> };
    like($content, qr/container1/, 'Tab pair container key');
    like($content, qr/tb0/,        'First tab pair');
    like($content, qr/tb1/,        'Second tab pair');
    like($content, qr/"a1\.png"/,  'Tab 0 file1');
    like($content, qr/"Desc1"/,    'Tab 0 desc1');
    like($content, qr/"a2\.png"/,  'Tab 0 file2');
    like($content, qr/"Desc2"/,    'Tab 0 desc2');
};

#-------------------------------------------------------------------------------
#  4. getpic_js inline code
#-------------------------------------------------------------------------------
subtest 'getpic_js inline code generation' => sub {
    my $tmp = tempdir(CLEANUP => 1);
    my $r = EulaReport::Resource->new(-outdir => $tmp, -mode => 'lazy');

    $r->add_vertab_images(1, ['a.png']);
    my $js = $r->getpic_js();

    like($js, qr{lazy_load_pre\.js},   'Pre-load script');
    like($js, qr{lazy_load_main\.js},  'Main script');
    like($js, qr{pic\.js\?callback},   'pic.js callback');
    like($js, qr{function getPic},     'getPic function definition');
    like($js, qr{addParentVerPic},     'addParentVerPic call');

    # inline mode returns empty
    my $r2 = EulaReport::Resource->new(-outdir => $tmp, -mode => 'inline');
    $r2->add_vertab_images(1, ['a.png']);
    is($r2->getpic_js, '', 'Inline mode getpic_js is empty');
};

#-------------------------------------------------------------------------------
#  5. Multiple container types in one resource
#-------------------------------------------------------------------------------
subtest 'multiple container types' => sub {
    my $tmp = tempdir(CLEANUP => 1);
    my $r = EulaReport::Resource->new(-outdir => $tmp, -mode => 'lazy');

    $r->add_vertab_images(1, ['v1.png']);
    $r->add_child_vtab_images(1, ['c1.png']);
    $r->add_child_vtab_images(2, ['c2.png']);
    $r->add_tab_pairs(1, [['a.png', '', 'b.png', '']]);
    $r->finalize();

    my $content = do { open my $fh, '<', "$tmp/src/js/pic.js"; local $/; <$fh> };

    like($content, qr/pvcontainer1/, 'vertab');
    like($content, qr/cvcontainer1/, 'child vtab 1');
    like($content, qr/cvcontainer2/, 'child vtab 2');
    like($content, qr/container1/,   'tab pairs');
};

#-------------------------------------------------------------------------------
#  6. Renderer integration
#-------------------------------------------------------------------------------
subtest 'renderer integration with resource' => sub {
    my $tmp = tempdir(CLEANUP => 1);
    my $resource = EulaReport::Resource->new(-outdir => $tmp, -mode => 'lazy');

    my $s = EulaReport::Node::Section->new(id => 'test', page_head => 0);
    $s->add_menu(title => 'M')
      ->add_image_grid(files => ['a.png', 'b.png'], names => ['A', 'B']);

    EulaReport::Numbering->new->apply($s);

    my $renderer = EulaReport::Renderer::HTML->new(
        -mode     => 'lazy',
        -resource => $resource,
    );
    my $html = $renderer->render($s);
    $resource->finalize();

    # pic.js should exist
    ok(-f "$tmp/src/js/pic.js", 'pic.js created via renderer integration');
    is($resource->has_data, 1, 'Resource has data after rendering');

    # HTML should have lazy-mode markers
    like($html, qr{parentVerticalTab1}, 'Vertical tab in HTML');
    # In lazy mode, image content divs are empty
    unlike($html, qr{src=}, 'No src= in image content (lazy mode)');
};

subtest 'renderer without resource does not crash' => sub {
    my $s = EulaReport::Node::Section->new(id => 'test2', page_head => 0);
    $s->add_menu(title => 'M')
      ->add_image_grid(files => ['a.png'], names => ['A']);

    EulaReport::Numbering->new->apply($s);

    my $renderer = EulaReport::Renderer::HTML->new(-mode => 'inline');
    my $html = $renderer->render($s);

    like($html, qr{parentVerticalTab1}, 'Renders normally without resource');
};

subtest 'renderer with resource in inline mode' => sub {
    my $tmp = tempdir(CLEANUP => 1);
    my $resource = EulaReport::Resource->new(-outdir => $tmp, -mode => 'inline');

    my $s = EulaReport::Node::Section->new(id => 'test3', page_head => 0);
    $s->add_menu(title => 'M')
      ->add_image_grid(files => ['a.png'], names => ['A']);

    EulaReport::Numbering->new->apply($s);

    my $renderer = EulaReport::Renderer::HTML->new(
        -mode     => 'inline',
        -resource => $resource,
    );
    my $html = $renderer->render($s);
    $resource->finalize();

    # In inline mode with resource, no pic.js should be created
    ok(!-f "$tmp/src/js/pic.js", 'No pic.js in inline mode');
    like($html, qr{src="}, 'Images have src= in inline mode');
};

#-------------------------------------------------------------------------------
#  7. JSON validity
#-------------------------------------------------------------------------------
subtest 'generated JSON is valid' => sub {
    my $tmp = tempdir(CLEANUP => 1);
    my $r = EulaReport::Resource->new(-outdir => $tmp, -mode => 'lazy');

    $r->add_vertab_images(1, ['path/with spaces.png', "file with ' quote.png"]);
    $r->add_tab_pairs(1, [[
        'complex"file.png', 'desc with "quotes"',
        "multi\nline.png",  'multi line desc',
    ]]);
    $r->finalize();

    my $content = do { open my $fh, '<', "$tmp/src/js/pic.js"; local $/; <$fh> };

    # Should contain properly escaped JSON
    like($content, qr/path\/with spaces\.png/,   'Path with spaces');
    like($content, qr/file with . quote\.png/s,  'File with single quote');
    like($content, qr/complex\\\"file\.png/,      'File with double quote escaped');

    # Verify getPic wrapper structure
    like($content, qr/^getPic\s*\(\{/, 'Starts with getPic({');
    like($content, qr/\}\s*\)\s*$/,  'Ends with })');
};

#-------------------------------------------------------------------------------
#  8. Deploy
#-------------------------------------------------------------------------------
subtest 'deploy with default src_root' => sub {
    my $tmp = tempdir(CLEANUP => 1);
    my $r = EulaReport::Resource->new(-outdir => $tmp);
    $r->deploy();

    ok(-d "$tmp/src", 'src dir created');
    ok(-f "$tmp/src/js/jquery.jumpto.js", 'default JS deployed');
    ok(-f "$tmp/src/css/report.css",       'default CSS deployed');
};

subtest 'deploy with custom src_root' => sub {
    my $src = tempdir(CLEANUP => 1);
    mkdir "$src/js";
    open my $fh, '>', "$src/js/custom.js" or die $!;
    print $fh 'custom';
    close $fh;

    my $out = tempdir(CLEANUP => 1);
    my $r = EulaReport::Resource->new(-outdir => $out, -src_root => $src);
    $r->deploy();

    ok(-f "$out/src/js/custom.js", 'custom src_root file deployed');
};

subtest 'deploy skips missing src_root' => sub {
    my $out = tempdir(CLEANUP => 1);
    my $r = EulaReport::Resource->new(
        -outdir   => $out,
        -src_root => '/nonexistent/xyz',
    );

    ok(eval { $r->deploy(); 1 }, 'deploy does not die on missing src_root');
    ok(-d "$out/src", 'src dir still created');
};

subtest 'deploy extra css and image dirs' => sub {
    my $css = tempdir(CLEANUP => 1);
    open my $fh1, '>', "$css/custom.css" or die $!;
    print $fh1 'css';
    close $fh1;

    my $img = tempdir(CLEANUP => 1);
    open my $fh2, '>', "$img/logo.png" or die $!;
    print $fh2 'img';
    close $fh2;

    my $out = tempdir(CLEANUP => 1);
    my $r = EulaReport::Resource->new(
        -outdir          => $out,
        -src_root        => '/nonexistent',   # 跳过默认部署，聚焦 extra
        -extra_css_dir   => $css,
        -extra_image_dir => $img,
    );
    $r->deploy();

    ok(-f "$out/src/css/custom.css",   'extra CSS deployed');
    ok(-f "$out/src/image/logo.png",   'extra image deployed');
};

subtest 'deploy skips missing extra dirs' => sub {
    my $out = tempdir(CLEANUP => 1);
    my $r = EulaReport::Resource->new(
        -outdir          => $out,
        -src_root        => '/nonexistent',
        -extra_css_dir   => '/nonexistent/css',
        -extra_image_dir => '/nonexistent/img',
    );

    ok(eval { $r->deploy(); 1 }, 'deploy does not die on missing extra dirs');
    ok(!-d "$out/src/css",   'no css dir created when extra css missing');
    ok(!-d "$out/src/image", 'no image dir created when extra image missing');
};

#-------------------------------------------------------------------------------
#  9. Error paths and defaults
#-------------------------------------------------------------------------------
subtest 'new requires outdir' => sub {
    ok(!eval { EulaReport::Resource->new(); 1 }, 'new without -outdir dies');
    like($@, qr/-outdir is required/, 'error message mentions -outdir');
};

subtest 'default mode is inline' => sub {
    my $tmp = tempdir(CLEANUP => 1);
    my $r = EulaReport::Resource->new(-outdir => $tmp);
    is($r->mode, 'inline', 'default mode inline');
};

subtest 'finalize lazy without data writes nothing' => sub {
    my $tmp = tempdir(CLEANUP => 1);
    my $r = EulaReport::Resource->new(-outdir => $tmp, -mode => 'lazy');

    $r->finalize();

    ok(!-f "$tmp/src/js/pic.js", 'no pic.js written when no data registered');
};

done_testing();
