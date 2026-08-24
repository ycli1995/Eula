use strict;
use warnings;
use Test::More;
use FindBin qw($Bin);
use lib "$Bin/../../lib";
use lib "$Bin/../../lib/vendor/lib/perl5";

use EulaReport::Node::Section;
use EulaReport::Node::Structure;
use EulaReport::Numbering;

#===============================================================================
#  EulaReport::Numbering 单元测试
#
#  覆盖：
#    1. 基本菜单 + 图片编号
#    2. 三级菜单层级编号
#    3. NextMenu 自动层级检测
#    4. 跨菜单计数器重置
#    5. 表格编号
#    6. 图文混排
#    7. 不可编号节点
#    8. NextMenu 最深层层级报错
#    9. 计数器状态查询
#   10. 空章节 + 边界情况
#===============================================================================

#-------------------------------------------------------------------------------
#  Helper: build a quick section and apply numbering
#-------------------------------------------------------------------------------
sub numbered_section {
    my ($id, $code) = @_;
    my $s = EulaReport::Node::Section->new(id => $id);
    $code->($s);
    EulaReport::Numbering->new->apply($s);
    return $s;
}

#-------------------------------------------------------------------------------
#  1. Basic menu + image numbering
#-------------------------------------------------------------------------------
subtest 'basic menu and image numbering' => sub {
    my $s = numbered_section('t1', sub {
        my $s = shift;
        $s->add_menu(title => 'Chapter 1')
          ->add_submenu(title => 'Section 1.1')
          ->add_image(file => 'a.png', caption => 'Image A');
    });

    my ($menu) = $s->children;
    my ($submenu) = $menu->children;
    my ($image) = $submenu->children;

    is($menu->get('number'),    '1',         'Menu number');
    is($submenu->get('number'), '1.1',       'SubMenu number');
    is($image->get('number'),   'Fig 1-1-1', 'Image number');
    is($image->get('number_raw'), '1-1-1',   'Image number_raw');

    # Add second submenu under same menu
    $menu->add_submenu(title => 'Section 1.2')
         ->add_image(file => 'b.png', caption => 'Image B');

    EulaReport::Numbering->new->apply($s);

    my ($sm1, $sm2) = $menu->children;
    my ($img1) = $sm1->children;
    my ($img2) = $sm2->children;

    is($sm2->get('number'),  '1.2',       'Second SubMenu number');
    is($img1->get('number'), 'Fig 1-1-1', 'First image keeps number');
    is($img2->get('number'), 'Fig 1-2-1', 'Second image number (sm incremented)');
};

#-------------------------------------------------------------------------------
#  2. Three-level menu hierarchy
#-------------------------------------------------------------------------------
subtest 'three-level menu hierarchy' => sub {
    my $s = numbered_section('t2', sub {
        my $s = shift;
        $s->add_menu(title => 'M1')
          ->add_submenu(title => 'SM1')
          ->add_ssubmenu(title => 'SSM1')
          ->add_image(file => 'd.png', caption => 'D');
    });

    my ($m)  = $s->children;
    my ($sm) = $m->children;
    my ($ssm) = $sm->children;
    my ($img) = $ssm->children;

    is($m->get('number'),   '1',         'Menu');
    is($sm->get('number'),  '1.1',       'SubMenu');
    is($ssm->get('number'), '1.1.1',     'SSubMenu');
    is($img->get('number'), 'Fig 1-1-1', 'Image under SSubMenu');

    # Add second ssubmenu under same submenu
    $sm->add_ssubmenu(title => 'SSM2')
       ->add_table(file => 't.tsv', caption => 'T');
    EulaReport::Numbering->new->apply($s);

    my ($ssm1, $ssm2) = $sm->children;
    is($ssm1->get('number'), '1.1.1', 'First SSubMenu keeps number');
    is($ssm2->get('number'), '1.1.2', 'Second SSubMenu number');
};

#-------------------------------------------------------------------------------
#  3. NextMenu auto-detection
#-------------------------------------------------------------------------------
subtest 'NextMenu auto-detection' => sub {
    # NextMenu at level 0 → acts as Menu
    my $s1 = numbered_section('t3a', sub {
        my $s = shift;
        $s->add_next_menu(title => 'Auto-Menu');
    });
    my ($nm1) = $s1->children;
    is($nm1->get('number'), '1', 'NextMenu at level 0 → Menu (number 1)');

    # NextMenu at level 1 → acts as SubMenu
    my $s2 = numbered_section('t3b', sub {
        my $s = shift;
        $s->add_menu(title => 'M')
          ->add_next_menu(title => 'Auto-Sub');
    });
    my ($m2) = $s2->children;
    my ($nm2) = $m2->children;
    is($nm2->get('number'), '1.1', 'NextMenu at level 1 → SubMenu (number 1.1)');

    # NextMenu at level 2 → acts as SSubMenu
    my $s3 = numbered_section('t3c', sub {
        my $s = shift;
        $s->add_menu(title => 'M')
          ->add_submenu(title => 'SM')
          ->add_next_menu(title => 'Auto-SSub');
    });
    my ($m3)  = $s3->children;
    my ($sm3) = $m3->children;
    my ($nm3) = $sm3->children;
    is($nm3->get('number'), '1.1.1', 'NextMenu at level 2 → SSubMenu (number 1.1.1)');
};

#-------------------------------------------------------------------------------
#  4. Counter reset across menus
#-------------------------------------------------------------------------------
subtest 'counter reset across menus' => sub {
    my $s = EulaReport::Node::Section->new(id => 't4');
    $s->add_menu(title => 'M1')
      ->add_image(file => 'a.png', caption => 'A');
    my ($m1) = $s->children;
    $m1->add_image(file => 'b.png', caption => 'B');

    $s->add_menu(title => 'M2')
      ->add_image(file => 'c.png', caption => 'C');
    my ($m1r, $m2) = $s->children;
    $m2->add_table(file => 't.tsv', caption => 'T');

    EulaReport::Numbering->new->apply($s);

    my @m1_children = $m1r->children;
    is($m1_children[0]->get('number'), 'Fig 1-0-1', 'M1 first image');
    is($m1_children[1]->get('number'), 'Fig 1-0-2', 'M1 second image');

    my @m2_children = $m2->children;
    is($m2_children[0]->get('number'), 'Fig 2-0-1', 'M2 image resets to 1');
    is($m2_children[1]->get('number'), 'Tab 2-0-1', 'M2 table (shared counter)');
};

#-------------------------------------------------------------------------------
#  5. SubMenu-level counter reset
#-------------------------------------------------------------------------------
subtest 'submenu-level counter reset' => sub {
    my $s = EulaReport::Node::Section->new(id => 't5');
    $s->add_menu(title => 'M')
      ->add_submenu(title => 'SM1')
      ->add_image(file => 'a.png', caption => 'A');

    my ($m) = $s->children;
    my ($sm1) = $m->children;
    $sm1->add_image(file => 'b.png', caption => 'B');

    $m->add_submenu(title => 'SM2')
      ->add_image(file => 'c.png', caption => 'C');

    EulaReport::Numbering->new->apply($s);

    my ($sm1r, $sm2) = $m->children;

    my @sm1_imgs = $sm1r->children;
    is($sm1_imgs[0]->get('number'), 'Fig 1-1-1', 'SM1 first image');
    is($sm1_imgs[1]->get('number'), 'Fig 1-1-2', 'SM1 second image');

    my ($sm2_img) = $sm2->children;
    is($sm2_img->get('number'), 'Fig 1-2-1', 'SM2 image resets to 1');
};

#-------------------------------------------------------------------------------
#  6. Table numbering
#-------------------------------------------------------------------------------
subtest 'table numbering' => sub {
    my $s = numbered_section('t6', sub {
        my $s = shift;
        $s->add_menu(title => 'M')
          ->add_submenu(title => 'SM')
          ->add_table(file => 't1.tsv', caption => 'T1');
    });

    my ($m)  = $s->children;
    my ($sm) = $m->children;
    my ($t1) = $sm->children;

    is($t1->get('number'),     'Tab 1-1-1', 'Table number');
    is($t1->get('number_raw'), '1-1-1',     'Table number_raw');

    # TableGroup shares the same counter
    $sm->add_table_group(files => ['x.tsv'], names => ['X']);
    EulaReport::Numbering->new->apply($s);

    my ($t1r, $tg) = $sm->children;
    is($t1r->get('number'), 'Tab 1-1-1', 'First table keeps number');
    is($tg->get('number'),  'Tab 1-1-2', 'TableGroup shares tab counter');
};

#-------------------------------------------------------------------------------
#  7. Mixed image and table sharing independent counters
#-------------------------------------------------------------------------------
subtest 'image and table independent counters' => sub {
    my $s = EulaReport::Node::Section->new(id => 't7');
    $s->add_menu(title => 'M');
    my ($m) = $s->children;
    $m->add_image(file => 'i1.png', caption => 'I1');
    $m->add_table(file => 't1.tsv', caption => 'T1');
    $m->add_image(file => 'i2.png', caption => 'I2');
    $m->add_table(file => 't2.tsv', caption => 'T2');

    EulaReport::Numbering->new->apply($s);

    my @children = $m->children;
    is($children[0]->get('number'), 'Fig 1-0-1', 'Image 1');
    is($children[1]->get('number'), 'Tab 1-0-1', 'Table 1 (own counter)');
    is($children[2]->get('number'), 'Fig 1-0-2', 'Image 2 (image counter)');
    is($children[3]->get('number'), 'Tab 1-0-2', 'Table 2 (table counter)');
};

#-------------------------------------------------------------------------------
#  8. Unnumbered nodes
#-------------------------------------------------------------------------------
subtest 'unnumbered nodes' => sub {
    my $s = numbered_section('t8', sub {
        my $s = shift;
        $s->add_menu(title => 'M')
          ->add_description(text => 'Some text');
    });

    my ($m) = $s->children;
    my ($desc) = $m->children;

    is($desc->get('number'), undef, 'Description has no number');

    # FileList
    $m->add_file_list(files => ['a.txt'], descriptions => ['File A']);
    EulaReport::Numbering->new->apply($s);

    my ($desc_r, $fl) = $m->children;
    is($fl->get('number'), undef, 'FileList has no number');

    # PageBreak
    $m->add_page_break();
    EulaReport::Numbering->new->apply($s);
    my ($desc_r2, $fl_r, $pb) = $m->children;
    is($pb->get('number'), undef, 'PageBreak has no number');

    # TabGroup itself is not numbered
    my $tg = EulaReport::Node::TabGroup->new(names => ['Tab1']);
    $tg->add_image(file => 'x.png', caption => 'X');
    EulaReport::Numbering->new->apply($tg);
    is($tg->get('number'), undef, 'TabGroup has no number');
    my ($tg_img) = $tg->children;
    is($tg_img->get('number'), 'Fig 0-0-1', 'But images inside TabGroup ARE numbered');
};

#-------------------------------------------------------------------------------
#  9. NextMenu error at deepest level
#-------------------------------------------------------------------------------
subtest 'NextMenu error at deepest level' => sub {
    my $s = EulaReport::Node::Section->new(id => 't9');
    $s->add_menu(title => 'M')
      ->add_next_menu(title => 'S')
      ->add_next_menu(title => 'SS')
      ->add_next_menu(title => 'ERR');  # 4th → should fail

    eval {
        EulaReport::Numbering->new->apply($s);
        fail('Should have thrown an error');
    };
    like($@, qr/NextMenu.*deepest level/, 'NextMenu at level 3 throws error');
};

#-------------------------------------------------------------------------------
# 10. Counter state queries
#-------------------------------------------------------------------------------
subtest 'counter state queries' => sub {
    my $num = EulaReport::Numbering->new;

    is($num->menu_cnt,     0, 'menu_cnt initial 0');
    is($num->submenu_cnt,  0, 'submenu_cnt initial 0');
    is($num->img_cnt,      0, 'img_cnt initial 0');
    is($num->tab_cnt,      0, 'tab_cnt initial 0');
    is($num->level,        0, 'level initial 0');

    my $s = EulaReport::Node::Section->new(id => 't10');
    $s->add_menu(title => 'M')
      ->add_image(file => 'a.png', caption => 'A');
    my ($m) = $s->children;
    $m->add_image(file => 'b.png', caption => 'B');

    $num->apply($s);

    is($num->menu_cnt,    1, 'menu_cnt after numbering');
    is($num->submenu_cnt, 0, 'submenu_cnt (no submenus)');
    is($num->img_cnt,     2, 'img_cnt = 2 images');
    is($num->tab_cnt,     0, 'tab_cnt = 0 tables');
    is($num->level,       1, 'level = at-menu');
};

#-------------------------------------------------------------------------------
# 11. Empty section (no menus)
#-------------------------------------------------------------------------------
subtest 'empty section' => sub {
    my $s = EulaReport::Node::Section->new(id => 't11');
    EulaReport::Numbering->new->apply($s);

    is($s->child_count, 0, 'Empty section has no children');
    is($s->get('number'), undef, 'Section itself is not numbered');

    ok(1, 'Numbering does not crash on empty section');
};

#-------------------------------------------------------------------------------
# 12. Multiple sections
#-------------------------------------------------------------------------------
subtest 'multiple sections' => sub {
    my $s = EulaReport::Node::Section->new(id => 't12');
    $s->add_menu(title => 'M1')->add_image(file => 'a.png', caption => 'A');
    $s->add_menu(title => 'M2')->add_image(file => 'b.png', caption => 'B');

    EulaReport::Numbering->new->apply($s);

    my ($m1, $m2) = $s->children;
    is($m1->get('number'), '1', 'M1 number');
    is($m2->get('number'), '2', 'M2 number');

    my ($img1) = $m1->children;
    my ($img2) = $m2->children;
    is($img1->get('number'), 'Fig 1-0-1', 'M1 image');
    is($img2->get('number'), 'Fig 2-0-1', 'M2 image (reset)');
};

#-------------------------------------------------------------------------------
# 13. All image types get numbered
#-------------------------------------------------------------------------------
subtest 'all image types get numbered' => sub {
    my $s = numbered_section('t13', sub {
        my $s = shift;
        $s->add_menu(title => 'M')
          ->add_image(file => 'a.png', caption => 'A');
    });

    my ($m) = $s->children;
    $m->add_image_pair(
        file1 => 'a.png', caption1 => 'A',
        file2 => 'b.png', caption2 => 'B',
    );
    $m->add_image_grid(files => ['x.png'], names => ['X']);
    $m->add_image_pair_grid(
        files1 => ['a.png'], files2 => ['b.png'], names => ['N'],
    );
    $m->add_image_matrix(
        files => [['a.png']], rownames => ['R'], colnames => ['C'],
    );
    $m->add_plot_grid(files => ['p.png']);

    EulaReport::Numbering->new->apply($s);

    my @kids = $m->children;
    is($kids[0]->get('number'), 'Fig 1-0-1', 'Image');
    is($kids[1]->get('number'), 'Fig 1-0-2', 'ImagePair');
    is($kids[2]->get('number'), 'Fig 1-0-3', 'ImageGrid');
    is($kids[3]->get('number'), 'Fig 1-0-4', 'ImagePairGrid');
    is($kids[4]->get('number'), 'Fig 1-0-5', 'ImageMatrix');
    is($kids[5]->get('number'), 'Fig 1-0-6', 'PlotGrid');

    # All should have number_raw
    is($kids[0]->get('number_raw'), '1-0-1', 'Image raw');
    is($kids[5]->get('number_raw'), '1-0-6', 'PlotGrid raw');
};

#-------------------------------------------------------------------------------
# 14. Numbering accessors on numbered node
#-------------------------------------------------------------------------------
subtest 'number via get() after apply' => sub {
    my $s = numbered_section('t14', sub {
        my $s = shift;
        $s->add_menu(title => 'M')
          ->add_submenu(title => 'SM')
          ->add_image(file => 'a.png', caption => 'A');
    });

    my ($m)  = $s->children;
    my ($sm) = $m->children;
    my ($img) = $sm->children;

    is($img->get('number'),     'Fig 1-1-1', 'get number');
    is($img->get('number_raw'), '1-1-1',     'get number_raw');

    # Verify we can still set other data after numbering
    $img->set('extra', 'value');
    is($img->get('extra'), 'value', 'Other data preserved after numbering');
    is($img->get('number'), 'Fig 1-1-1', 'Number still intact');
};

#-------------------------------------------------------------------------------
# 15. Error path: apply(undef)
#-------------------------------------------------------------------------------
subtest 'apply requires a node' => sub {
    eval {
        EulaReport::Numbering->new->apply(undef);
        fail('Should have thrown an error');
    };
    like($@, qr/expects a node/, 'apply(undef) throws error');
};

#-------------------------------------------------------------------------------
# 16. apply returns self for chaining
#-------------------------------------------------------------------------------
subtest 'apply returns self for chaining' => sub {
    my $s = EulaReport::Node::Section->new(id => 't15');
    my $num = EulaReport::Numbering->new;

    my $ret = $num->apply($s);
    is($ret, $num, 'apply returns the numbering instance');
};

#-------------------------------------------------------------------------------
# 17. SSubMenu 不重置 img/tab 计数器（历史行为）
#-------------------------------------------------------------------------------
subtest 'ssubmenu does not reset img/tab counters' => sub {
    my $s = EulaReport::Node::Section->new(id => 't16');
    $s->add_menu(title => 'M')
      ->add_submenu(title => 'SM')
      ->add_image(file => 'a.png', caption => 'A');

    my ($m)  = $s->children;
    my ($sm) = $m->children;
    $sm->add_ssubmenu(title => 'SSM1')
       ->add_image(file => 'b.png', caption => 'B');
    $sm->add_ssubmenu(title => 'SSM2')
       ->add_image(file => 'c.png', caption => 'C');

    EulaReport::Numbering->new->apply($s);

    my ($imgA, $ssm1, $ssm2) = $sm->children;
    my ($imgB) = $ssm1->children;
    my ($imgC) = $ssm2->children;

    is($imgA->get('number'), 'Fig 1-1-1', 'image before ssubmenu');
    # 历史行为：进入 SSubMenu 不重置 img/tab 计数器（对齐旧 GDHR 被注释掉的逻辑）
    is($imgB->get('number'), 'Fig 1-1-2', 'img counter continues across ssubmenu');
    is($imgC->get('number'), 'Fig 1-1-3', 'img counter still continues');
};

#-------------------------------------------------------------------------------
# 18. 同一实例重复 apply 会累加计数器（行为锁定）
#-------------------------------------------------------------------------------
subtest 'repeated apply on same instance accumulates' => sub {
    my $s = EulaReport::Node::Section->new(id => 't17');
    $s->add_menu(title => 'M')
      ->add_image(file => 'a.png', caption => 'A');

    my $num = EulaReport::Numbering->new;
    $num->apply($s);

    my ($m)   = $s->children;
    my ($img) = $m->children;
    is($img->get('number'), 'Fig 1-0-1', 'first apply');

    # 同一实例再次 apply：计数器不会重置，编号会累加
    $num->apply($s);
    is($m->get('number'),   '2',         'menu renumbered to 2');
    is($img->get('number'), 'Fig 2-0-1', 'image renumbered with new menu');
};

done_testing();
