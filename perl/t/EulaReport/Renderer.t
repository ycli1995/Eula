use strict;
use warnings;
use Test::More;
use FindBin qw($Bin);
use lib "$Bin/../../lib";
use lib "$Bin/../../lib/vendor/lib/perl5";

use File::Temp qw(tempdir);
use EulaReport::Node;
use EulaReport::Node::Section;
use EulaReport::Node::Structure;
use EulaReport::Numbering;
use EulaReport::Renderer::HTML;
use EulaReport::Resource;

#===============================================================================
#  EulaReport::Renderer::HTML 单元测试
#
#  覆盖：
#    1. 标题节点渲染（h3/h5/h4）
#    2. 单图/双图渲染
#    3. ImageGrid / ImagePairGrid / ImageMatrix / PlotGrid
#    4. Table 渲染（matrix + file）
#    5. TableGroup 渲染
#    6. Description / FileList
#    7. TabGroup 容器
#    8. PageBreak / Section
#    9. 渲染模式（inline vs lazy）
#   10. Check / Help 图标
#===============================================================================

# Helper: build + number + render
sub render_section {
    my ($id, $page_head, $code) = @_;
    my $s = EulaReport::Node::Section->new(id => $id, page_head => ($page_head // 0));
    $code->($s);
    EulaReport::Numbering->new->apply($s);
    my $r = EulaReport::Renderer::HTML->new(-mode => 'inline', -company => 'TEST');
    return $r->render($s);
}

#-------------------------------------------------------------------------------
#  1. Menu / SubMenu / SSubMenu rendering
#-------------------------------------------------------------------------------
subtest 'menu rendering' => sub {
    my $html = render_section('t1', 0, sub {
        my $s = shift;
        $s->add_menu(title => 'Menu Title', check => 1);
    });

    like($html, qr{<h3},  'Menu uses h3 tag');
    like($html, qr{1 Menu Title}, 'Menu includes number and title');
    like($html, qr{yes\.png},     'Check icon present');

    $html = render_section('t1b', 0, sub {
        my $s = shift;
        $s->add_menu(title => 'M', help => 'doc.html');
    });
    like($html, qr{help\.png}, 'Help icon present');
};

subtest 'submenu rendering' => sub {
    my $html = render_section('t2', 0, sub {
        my $s = shift;
        $s->add_menu(title => 'M')
          ->add_submenu(title => 'SM');
    });

    like($html, qr{<h5},     'SubMenu uses h5 tag');
    like($html, qr{1\.1 SM}, 'SubMenu includes dotted number');

    $html = render_section('t2b', 0, sub {
        my $s = shift;
        $s->add_menu(title => 'M', check => 0)
          ->add_submenu(title => 'SM', check => 2);
    });
    like($html, qr{no\.png},  'Check=0 icon');
    like($html, qr{warn\.png}, 'Check=2 icon');
};

subtest 'ssubmenu rendering' => sub {
    my $html = render_section('t3', 0, sub {
        my $s = shift;
        $s->add_menu(title => 'M')
          ->add_submenu(title => 'SM')
          ->add_ssubmenu(title => 'SSM');
    });

    like($html, qr{<h4},        'SSubMenu uses h4 tag');
    like($html, qr{1\.1\.1 SSM}, 'SSubMenu includes triple-dotted number');
};

#-------------------------------------------------------------------------------
#  2. NextMenu auto-level rendering
#-------------------------------------------------------------------------------
subtest 'nextmenu rendering' => sub {
    # level 0 → h3
    my $html = render_section('t4a', 0, sub {
        my $s = shift;
        $s->add_next_menu(title => 'Auto');
    });
    like($html, qr{<h3}, 'NextMenu level 0 → h3');

    # level 1 → h5
    $html = render_section('t4b', 0, sub {
        my $s = shift;
        $s->add_menu(title => 'M')
          ->add_next_menu(title => 'Auto');
    });
    like($html, qr{<h5.*1\.1 Auto}, 'NextMenu level 1 → h5');

    # level 2 → h4
    $html = render_section('t4c', 0, sub {
        my $s = shift;
        $s->add_menu(title => 'M')
          ->add_submenu(title => 'SM')
          ->add_next_menu(title => 'Auto');
    });
    like($html, qr{<h4.*1\.1\.1 Auto}, 'NextMenu level 2 → h4');
};

#-------------------------------------------------------------------------------
#  3. Image rendering
#-------------------------------------------------------------------------------
subtest 'image rendering' => sub {
    my $html = render_section('t5', 0, sub {
        my $s = shift;
        $s->add_menu(title => 'M')
          ->add_image(file => 'plot.png', caption => 'My Plot', width => '80%');
    });

    like($html, qr{pic_table},        'Image uses pic_table class');
    like($html, qr{src="plot\.png"}, 'Plain filename unchanged');
    like($html, qr{width="80%"},      'Width attribute');
    like($html, qr{Fig 1-0-1},        'Number in caption');
    like($html, qr{My Plot},          'Caption text');
};

#-------------------------------------------------------------------------------
#  4. ImagePair rendering
#-------------------------------------------------------------------------------
subtest 'image pair rendering' => sub {
    my $html = render_section('t6', 0, sub {
        my $s = shift;
        $s->add_menu(title => 'M')
          ->add_image_pair(
              file1 => 'a.png', caption1 => 'Left',
              file2 => 'b.png', caption2 => 'Right',
          );
    });

    like($html, qr{a\.png}, 'File1 present');
    like($html, qr{b\.png}, 'File2 present');
    like($html, qr{Left},   'Caption1');
    like($html, qr{Right},  'Caption2');
    like($html, qr{Fig 1-0-1.*Fig 1-0-1}s, 'Both share same number');
    # 两列宽度应占 (100-space)/2
    like($html, qr{width: 45%}, 'Column width 45%');
};

#-------------------------------------------------------------------------------
#  5. ImageGrid rendering
#-------------------------------------------------------------------------------
subtest 'image grid rendering' => sub {
    my $html = render_section('t7', 0, sub {
        my $s = shift;
        $s->add_menu(title => 'M')
          ->add_image_grid(
              files   => ['a.png', 'b.png'],
              names   => ['First', 'Second'],
              caption => 'Grid Title',
              note    => 'Some note',
          );
    });

    like($html, qr{parentVerticalTab1}, 'Vertical tab container');
    like($html, qr{First},              'First tab name');
    like($html, qr{Second},             'Second tab name');
    like($html, qr{resp-vtabs-list},    'Tab list element');
    like($html, qr{Fig 1-0-1},          'Number');
    like($html, qr{Grid Title},         'Caption');
    like($html, qr{Some note},          'Note');
};

#-------------------------------------------------------------------------------
#  6. ImagePairGrid rendering
#-------------------------------------------------------------------------------
subtest 'image pair grid rendering' => sub {
    my $html = render_section('t8', 0, sub {
        my $s = shift;
        $s->add_menu(title => 'M')
          ->add_image_pair_grid(
              files1   => ['a1.png'],
              files2   => ['a2.png'],
              names    => ['Sample A'],
              caption  => 'Pair Grid',
          );
    });

    like($html, qr{parentVerticalTab1}, 'Vertical tab');
    like($html, qr{Sample A},           'Tab name');
    like($html, qr{a1\.png},            'File1 present');
    like($html, qr{a2\.png},            'File2 present');
    like($html, qr{Fig 1-0-1},          'Number');
};

#-------------------------------------------------------------------------------
#  7. ImageMatrix rendering
#-------------------------------------------------------------------------------
subtest 'image matrix rendering' => sub {
    my $html = render_section('t9', 0, sub {
        my $s = shift;
        $s->add_menu(title => 'M')
          ->add_image_matrix(
              files    => [['a.png'], ['b.png']],
              rownames => ['R1'],
              colnames => ['C1', 'C2'],
              caption  => 'Matrix',
          );
    });

    like($html, qr{parentHorizontalTab}, 'Outer horizontal tabs');
    like($html, qr{ChildVerticalTab},    'Inner vertical tabs');
    like($html, qr{C1},                  'Column name');
    like($html, qr{R1},                  'Row name');
    like($html, qr{Fig 1-0-1},           'Number');
};

#-------------------------------------------------------------------------------
#  8. PlotGrid rendering
#-------------------------------------------------------------------------------
subtest 'plot grid rendering' => sub {
    my $html = render_section('t10', 0, sub {
        my $s = shift;
        $s->add_menu(title => 'M')
          ->add_plot_grid(
              files   => ['a.png', 'b.png'],
              ncol    => 2,
              caption => 'Grid',
          );
    });

    like($html, qr{pic_table}, 'Table class');
    like($html, qr{Fig 1-0-1}, 'Number');
    like($html, qr{Grid},      'Caption');
};

#-------------------------------------------------------------------------------
#  9. Table rendering
#-------------------------------------------------------------------------------
subtest 'table rendering from matrix' => sub {
    my $html = render_section('t11', 0, sub {
        my $s = shift;
        $s->add_menu(title => 'M')
          ->add_table(
              matrix  => [['Name', 'Value'], ['A', 10], ['B', 20]],
              caption => 'Test Table',
          );
    });

    like($html, qr{func_table}, 'Default class');
    like($html, qr{Tab 1-0-1},  'Table number');
    like($html, qr{Test Table}, 'Caption');
    like($html, qr{<th>Name</th>}, 'Header row');
    like($html, qr{<td>A</td>},    'Data row A');
    like($html, qr{<td>B</td>},    'Data row B');
};

subtest 'table with no_order' => sub {
    my $html = render_section('t12', 0, sub {
        my $s = shift;
        $s->add_menu(title => 'M')
          ->add_table(
              matrix   => [['X']],
              no_order => 1,
          );
    });

    unlike($html, qr{<caption>}, 'No caption when no_order');
};

subtest 'table with max_chars abbreviation' => sub {
    my $html = render_section('t13', 0, sub {
        my $s = shift;
        $s->add_menu(title => 'M')
          ->add_table(
              matrix    => [['VeryLongHeaderName']],
              max_chars => 10,
          );
    });

    like($html, qr{abbrTab},  'Abbreviation class applied');
    like($html, qr{data=10}, 'Data attribute for max_chars');
};

subtest 'table with omits' => sub {
    my $html = render_section('t14', 0, sub {
        my $s = shift;
        $s->add_menu(title => 'M')
          ->add_table(
              matrix => [['A', 'B', 'C', 'D']],
              omits  => '2-3',
              header => 1,
          );
    });

    like($html, qr{\.\.\.}, 'Omitted columns shown as ...');
};

#-------------------------------------------------------------------------------
# 10. TableGroup rendering
#-------------------------------------------------------------------------------
subtest 'table group rendering' => sub {
    my $s = EulaReport::Node::Section->new(id => 't15', page_head => 0);
    $s->add_menu(title => 'M')
      ->add_table_group(
          files       => ['/dev/null', '/dev/null'],
          names       => ['T1', 'T2'],
          orientation => 'vertical',
          caption     => 'Tables',
      );
    EulaReport::Numbering->new->apply($s);
    my $r = EulaReport::Renderer::HTML->new(-mode => 'inline');
    my $html = $r->render($s);

    like($html, qr{parentVerticalTab}, 'Vertical tab container');
    like($html, qr{T1},                'First tab name');
    like($html, qr{T2},                'Second tab name');
    like($html, qr{Tab 1-0-1},         'Table group number');
};

#-------------------------------------------------------------------------------
# 11. Description / FileList
#-------------------------------------------------------------------------------
subtest 'description rendering' => sub {
    my $html = render_section('t16', 0, sub {
        my $s = shift;
        $s->add_menu(title => 'M')
          ->add_description(text => 'Hello World');
    });

    like($html, qr{<p.*>Hello World</p>}, 'Paragraph wrapping');

    $html = render_section('t16b', 0, sub {
        my $s = shift;
        $s->add_menu(title => 'M')
          ->add_description(text => 'code', pre => 1);
    });

    like($html, qr{<pre>code</pre>}, 'Preformatted mode');
};

subtest 'file list rendering' => sub {
    my $html = render_section('t17', 0, sub {
        my $s = shift;
        $s->add_menu(title => 'M');
        my ($m) = $s->children;
        $m->add_file_list(
            files        => ['data/file1.txt'],
            descriptions => ['First file'],
        );
    });

    like($html, qr{<ul},     'Unordered list');
    like($html, qr{<li>},    'List item');
    like($html, qr{file1\.txt}, 'Filename');
    like($html, qr{First file}, 'Description');
};

#-------------------------------------------------------------------------------
# 12. TabGroup
#-------------------------------------------------------------------------------
subtest 'tab group rendering' => sub {
    my $html = render_section('t18', 0, sub {
        my $s = shift;
        my $tg = $s->add_menu(title => 'M')
                    ->add_tab_group(
                        names       => ['Tab A', 'Tab B'],
                        orientation => 'horizontal',
                    );
        $tg->add_image(file => 'a.png', caption => 'A');
        $tg->add_image(file => 'b.png', caption => 'B');
    });

    like($html, qr{parentHorizontalTab1}, 'Horizontal tab ID');
    like($html, qr{Tab A},                'Tab name A');
    like($html, qr{Tab B},                'Tab name B');
    like($html, qr{Fig 1-0-1},            'Nested image inherits menu numbering');
};

#-------------------------------------------------------------------------------
# 13. PageBreak / Section header
#-------------------------------------------------------------------------------
subtest 'page break rendering' => sub {
    my $html = render_section('t19', 1, sub {
        my $s = shift;
        $s->add_menu(title => 'M');
    });
    # page_head=1 (default for section with page_break)
    like($html, qr{<section}, 'Section tag');
};

subtest 'section with page_break' => sub {
    my $s = EulaReport::Node::Section->new(id => 't20', page_break => 1);
    $s->add_menu(title => 'M');
    EulaReport::Numbering->new->apply($s);
    my $r = EulaReport::Renderer::HTML->new(
        -mode    => 'inline',
        -company => 'MyCompany',
        -company_fullname => 'MyCompany Full',
        -logo    => 'my_logo.png',
    );
    my $html = $r->render($s);

    like($html, qr{page-break-after:always}, 'Page break div');
    like($html, qr{my_logo\.png},            'Custom logo');
    like($html, qr{MyCompany Full},               'Company name in header');
};

#-------------------------------------------------------------------------------
# 14. Lazy vs inline mode
#-------------------------------------------------------------------------------
subtest 'lazy mode uses data-src' => sub {
    my $s = EulaReport::Node::Section->new(id => 't21', page_head => 0);
    $s->add_menu(title => 'M')
      ->add_image(file => 'lazy.png', caption => 'L');
    EulaReport::Numbering->new->apply($s);
    my $rl = EulaReport::Renderer::HTML->new(-mode => 'lazy');
    my $html = $rl->render($s);

    like($html, qr{data-src="lazy\.png"}, 'Lazy mode uses data-src');
};

subtest 'inline mode uses src' => sub {
    my $s = EulaReport::Node::Section->new(id => 't22', page_head => 0);
    $s->add_menu(title => 'M')
      ->add_image(file => 'inline.png', caption => 'I');
    EulaReport::Numbering->new->apply($s);
    my $ri = EulaReport::Renderer::HTML->new(-mode => 'inline');
    my $html = $ri->render($s);

    like($html, qr{src="inline\.png"}, 'Inline mode uses src');
};

#-------------------------------------------------------------------------------
# 15. Container DOM ID uniqueness
#-------------------------------------------------------------------------------
subtest 'container IDs increment correctly' => sub {
    my $s = EulaReport::Node::Section->new(id => 't23', page_head => 0);
    $s->add_menu(title => 'M');
    my ($m) = $s->children;
    $m->add_image_grid(files => ['a.png'], names => ['A']);
    $m->add_image_grid(files => ['b.png'], names => ['B']);

    EulaReport::Numbering->new->apply($s);
    my $r = EulaReport::Renderer::HTML->new(-mode => 'inline');
    my $html = $r->render($s);

    like($html, qr{parentVerticalTab1}, 'First grid gets ID 1');
    like($html, qr{parentVerticalTab2}, 'Second grid gets ID 2');
};

#-------------------------------------------------------------------------------
# 16. Edge cases
#-------------------------------------------------------------------------------
subtest 'empty section renders nothing' => sub {
    my $s = EulaReport::Node::Section->new(id => 't24', page_head => 0);
    EulaReport::Numbering->new->apply($s);
    my $r = EulaReport::Renderer::HTML->new(-mode => 'inline');
    my $html = $r->render($s);

    # Should still have the section wrapper but no content
    like($html, qr{<section}, 'Section tag present');
    unlike($html, qr{<h[345]}, 'No menu tags');
};

subtest 'image path normalization' => sub {
    my $s = EulaReport::Node::Section->new(id => 't25', page_head => 0);
    $s->add_menu(title => 'M')
      ->add_image(file => '../image/a.png', caption => 'A');
    EulaReport::Numbering->new->apply($s);
    my $r = EulaReport::Renderer::HTML->new(-mode => 'inline');
    my $html = $r->render($s);
    like($html, qr{src="src/image/a\.png"}, '../image/ stripped');

    $s = EulaReport::Node::Section->new(id => 't25b', page_head => 0);
    $s->add_menu(title => 'M')
      ->add_image(file => 'image/b.png', caption => 'B');
    EulaReport::Numbering->new->apply($s);
    $html = $r->render($s);
    like($html, qr{src="src/image/b\.png"}, 'image/ prefix added');
};

subtest 'SSubMenu with no children' => sub {
    my $html = render_section('t26', 0, sub {
        my $s = shift;
        $s->add_menu(title => 'M')
          ->add_submenu(title => 'SM')
          ->add_ssubmenu(title => 'SSM');
    });

    like($html, qr{<h4.*1\.1\.1 SSM</h4>}, 'SSubMenu renders even without children');
};

#-------------------------------------------------------------------------------
# 17. mode 一致性校验
#-------------------------------------------------------------------------------
subtest 'renderer mode must match resource mode' => sub {
    my $res_lazy = EulaReport::Resource->new(
        -outdir => tempdir(CLEANUP => 1),
        -mode   => 'lazy',
    );

    eval {
        EulaReport::Renderer::HTML->new(-mode => 'inline', -resource => $res_lazy);
        fail('mismatched mode should die');
    };
    like($@, qr/does not match resource mode/, 'mismatch error message');

    # 一致时正常构造
    my $ok = EulaReport::Renderer::HTML->new(-mode => 'lazy', -resource => $res_lazy);
    isa_ok($ok, 'EulaReport::Renderer::HTML');
};

#-------------------------------------------------------------------------------
# 18. 防御路径：render(undef) 与未注册节点类型
#-------------------------------------------------------------------------------
subtest 'render undef returns empty string' => sub {
    my $r = EulaReport::Renderer::HTML->new(-mode => 'inline');
    is($r->render(undef), '', 'render(undef) is empty');
};

subtest 'unregistered node type is silently skipped' => sub {
    # 基类节点 type 为 ''，未注册 → 静默跳过
    my $bare = EulaReport::Node->new();
    my $r = EulaReport::Renderer::HTML->new(-mode => 'inline');
    is($r->render($bare), '', 'unregistered type renders empty');
};

#-------------------------------------------------------------------------------
# 19. 容器计数器 accessor
#-------------------------------------------------------------------------------
subtest 'container counter accessors' => sub {
    my $s = EulaReport::Node::Section->new(id => 't27', page_head => 0);
    my $m = $s->add_menu(title => 'M');
    $m->add_image_grid(files => ['a.png'], names => ['A']);              # vtab
    $m->add_tab_group(names => ['A'], orientation => 'horizontal');     # htab
    $m->add_tab_group(names => ['A'], orientation => 'child_vertical'); # child vtab

    EulaReport::Numbering->new->apply($s);
    my $r = EulaReport::Renderer::HTML->new(-mode => 'inline');
    $r->render($s);

    is($r->vtabs_cnt,       1, 'vtabs_cnt');
    is($r->htabs_cnt,       1, 'htabs_cnt');
    is($r->child_vtabs_cnt, 1, 'child_vtabs_cnt');
};

#-------------------------------------------------------------------------------
# 20. 表格文件缺失警告与占位符
#-------------------------------------------------------------------------------
subtest 'table missing file renders placeholder with filename' => sub {
    my $html = render_section('t28', 0, sub {
        my $s = shift;
        $s->add_menu(title => 'M')
          ->add_table(file => '/nonexistent/nope.tsv', caption => 'T');
    });

    like($html, qr{no data source}, 'placeholder present');
    like($html, qr{nope\.tsv}, 'placeholder mentions missing file');
};

done_testing();
