use strict;
use warnings;
use Test::More;
use FindBin qw($Bin);
use lib "$Bin/../../lib";
use lib "$Bin/../../lib/vendor/lib/perl5";

use EulaReport::Node;
use EulaReport::Node::Section;
use EulaReport::Node::Menu;
use EulaReport::Node::Image;
use EulaReport::Node::Table;
use EulaReport::Node::Text;
use EulaReport::Node::Structure;

#===============================================================================
#  EulaReport::Node 基类 + 各节点子模块单元测试
#
#  覆盖：
#    1. 基类契约（构造 / 子节点操作 / 属性访问 / 类型 / 叶子保护）
#    2. 各节点类型构造校验（必需字段 / 默认值 / 数组校验 / is_leaf）
#===============================================================================

#-------------------------------------------------------------------------------
#  1. 基类契约
#-------------------------------------------------------------------------------
subtest 'node construction and defaults' => sub {
    my $n = EulaReport::Node->new(foo => 'bar');

    isa_ok($n, 'EulaReport::Node');
    is($n->get('foo'), 'bar', 'data stored');
    ok(!$n->is_leaf, 'base node defaults to container');
    is($n->child_count, 0, 'no children initially');
    ok(!$n->has_children, 'has_children false initially');
};

subtest 'add_child returns child for chaining' => sub {
    my $n = EulaReport::Node->new();
    my $c1 = EulaReport::Node->new();
    my $c2 = EulaReport::Node->new();

    is($n->add_child($c1), $c1, 'add_child returns child');
    $n->add_child($c2);
    is($n->child_count, 2, 'two children');
    ok($n->has_children, 'has_children true');
    is_deeply([ $n->children ], [ $c1, $c2 ], 'children order preserved');
};

subtest 'get set and data_hash' => sub {
    my $n = EulaReport::Node->new(a => 1);

    is($n->set('b', 2), $n, 'set returns self');
    is($n->get('a'), 1, 'get a');
    is($n->get('b'), 2, 'get b');
    is($n->get('missing'), undef, 'missing key returns undef');
    is_deeply($n->data_hash, { a => 1, b => 2 }, 'data_hash contents');
};

subtest 'type returns lowercase short name' => sub {
    is(EulaReport::Node::Image->new(file => 'x', caption => 'c')->type,
        'image', 'Image type');
    is(EulaReport::Node::ImagePairGrid->new(
        files1 => ['a'], files2 => ['b'], names => ['n'])->type,
        'imagepairgrid', 'ImagePairGrid type');
    is(EulaReport::Node::Menu->new(title => 't')->type,
        'menu', 'Menu type');
};

subtest 'leaf node cannot add_child' => sub {
    my $img = EulaReport::Node::Image->new(file => 'x', caption => 'c');
    ok($img->is_leaf, 'Image is leaf');

    eval { $img->add_child(EulaReport::Node->new()) };
    like($@, qr/leaf node, cannot add child/, 'leaf add_child throws');
};

subtest '_require_fields reports missing fields' => sub {
    eval { EulaReport::Node::Image->new(file => 'x') };
    like($@, qr/-caption is required/, 'missing caption reported');

    eval { EulaReport::Node::Menu->new() };
    like($@, qr/-title is required/, 'missing title reported');
};

subtest '_add_child_class helper' => sub {
    my $menu = EulaReport::Node::Menu->new(title => 'M');
    my $img = $menu->_add_child_class(
        'EulaReport::Node::Image',
        'EulaReport::Node::Image',
        file => 'a.png', caption => 'c',
    );

    isa_ok($img, 'EulaReport::Node::Image');
    is($menu->child_count, 1, 'child added');
};

#-------------------------------------------------------------------------------
#  2. Section
#-------------------------------------------------------------------------------
subtest 'section construction' => sub {
    eval { EulaReport::Node::Section->new() };
    like($@, qr/-id is required/, 'id required');

    my $s = EulaReport::Node::Section->new(id => 'sec', page_break => 1);
    is($s->get('page_break'), 1, 'page_break set');
    is($s->get('page_head'), 0, 'page_head default 0');
    ok(!$s->is_leaf, 'section is container');
};

#-------------------------------------------------------------------------------
#  3. Menu 家族
#-------------------------------------------------------------------------------
subtest 'menu family construction and defaults' => sub {
    for my $pair (
        [ 'EulaReport::Node::Menu',     'menu' ],
        [ 'EulaReport::Node::SubMenu',  'submenu' ],
        [ 'EulaReport::Node::SSubMenu', 'ssubmenu' ],
        [ 'EulaReport::Node::NextMenu', 'nextmenu' ],
    ) {
        my ($pkg, $type) = @$pair;
        my $n = $pkg->new(title => 'T', check => 1, help => 'h.html');

        is($n->get('title'), 'T',      "$type title");
        is($n->get('check'), 1,        "$type check");
        is($n->get('help'), 'h.html',  "$type help");
        is($n->get('class'), undef,    "$type class default undef");
        is($n->get('id'), undef,       "$type id default undef");
        ok(!$n->is_leaf,               "$type is container");
    }
};

#-------------------------------------------------------------------------------
#  4. Image 家族
#-------------------------------------------------------------------------------
subtest 'image construction and defaults' => sub {
    my $img = EulaReport::Node::Image->new(file => 'a.png', caption => 'A');
    is($img->get('width'), 'auto', 'width default auto');
    is($img->get('help'), undef, 'help default undef');
    ok($img->is_leaf, 'Image is leaf');

    my $pair = EulaReport::Node::ImagePair->new(
        file1 => 'a', caption1 => 'A', file2 => 'b', caption2 => 'B',
    );
    is($pair->get('space'), 10, 'space default 10');
    ok($pair->is_leaf, 'ImagePair is leaf');
};

subtest 'image grid array validation' => sub {
    eval { EulaReport::Node::ImageGrid->new(files => 'not-array', names => []) };
    like($@, qr/ARRAY/, 'files must be ARRAY ref');

    eval { EulaReport::Node::ImageGrid->new(files => ['a'], names => ['A', 'B']) };
    like($@, qr/equal/, 'files/names length mismatch');

    my $g = EulaReport::Node::ImageGrid->new(files => ['a'], names => ['A']);
    is($g->get('caption'), '', 'caption default empty');
    is($g->get('note'), '', 'note default empty');
    ok($g->is_leaf, 'ImageGrid is leaf');
};

subtest 'image pair grid and matrix construction' => sub {
    my $pg = EulaReport::Node::ImagePairGrid->new(
        files1 => ['a'], files2 => ['b'], names => ['N'],
    );
    is($pg->get('descs1'), undef, 'descs1 default undef');
    ok($pg->is_leaf, 'ImagePairGrid is leaf');

    eval {
        EulaReport::Node::ImagePairGrid->new(
            files1 => ['a'], files2 => ['b'], names => ['N1', 'N2'],
        );
    };
    like($@, qr/length mismatch/, 'pair grid length check');

    my $mx = EulaReport::Node::ImageMatrix->new(
        files => [['a']], rownames => ['R'], colnames => ['C'],
    );
    is($mx->get('caption'), '', 'matrix caption default');
    ok($mx->is_leaf, 'ImageMatrix is leaf');
};

subtest 'plot grid construction and defaults' => sub {
    my $pg = EulaReport::Node::PlotGrid->new(files => ['p.png']);
    is($pg->get('byrow'), 1, 'byrow default 1');
    is($pg->get('ncol'), undef, 'ncol default undef');
    is($pg->get('nrow'), undef, 'nrow default undef');
    ok($pg->is_leaf, 'PlotGrid is leaf');
};

#-------------------------------------------------------------------------------
#  5. Table 家族
#-------------------------------------------------------------------------------
subtest 'table construction and defaults' => sub {
    eval { EulaReport::Node::Table->new() };
    like($@, qr/-file or -matrix is required/, 'requires file or matrix');

    my $t = EulaReport::Node::Table->new(file => 't.tsv');
    is($t->get('header'), 1, 'header default 1');
    is($t->get('top'), 10, 'top default 10');
    is($t->get('skip'), 0, 'skip default 0');
    is($t->get('class'), 'func_table', 'class default');
    is($t->get('width'), '100%', 'width default');
    is($t->get('no_order'), 0, 'no_order default 0');
    is($t->get('force'), 0, 'force default 0');
    ok($t->is_leaf, 'Table is leaf');

    my $tm = EulaReport::Node::Table->new(matrix => [['x']]);
    is($tm->get('file'), undef, 'matrix table has no file');
};

subtest 'table group construction and defaults' => sub {
    my $tg = EulaReport::Node::TableGroup->new(files => ['a'], names => ['A']);
    is($tg->get('orientation'), 'horizontal', 'orientation default horizontal');
    is($tg->get('caption'), '', 'caption default empty');
    ok($tg->is_leaf, 'TableGroup is leaf');

    eval { EulaReport::Node::TableGroup->new(files => ['a'], names => []) };
    like($@, qr/equal/, 'table group length check');
};

#-------------------------------------------------------------------------------
#  6. Text 家族
#-------------------------------------------------------------------------------
subtest 'text nodes construction' => sub {
    my $d = EulaReport::Node::Description->new(text => 'hello');
    is($d->get('pre'), 0, 'pre default 0');
    ok($d->is_leaf, 'Description is leaf');

    eval { EulaReport::Node::Description->new() };
    like($@, qr/-text is required/, 'text required');

    my $fl = EulaReport::Node::FileList->new(
        files => ['a'], descriptions => ['A'],
    );
    is($fl->get('short_dir'), 0, 'short_dir default 0');
    ok($fl->is_leaf, 'FileList is leaf');

    eval { EulaReport::Node::FileList->new(files => ['a'], descriptions => []) };
    like($@, qr/equal/, 'file list length check');
};

#-------------------------------------------------------------------------------
#  7. Structure 家族
#-------------------------------------------------------------------------------
subtest 'structure nodes construction' => sub {
    my $tg = EulaReport::Node::TabGroup->new(names => ['A']);
    is($tg->get('orientation'), 'vertical', 'TabGroup orientation default vertical');
    ok(!$tg->is_leaf, 'TabGroup is container');

    eval { EulaReport::Node::TabGroup->new(names => 'not-array') };
    like($@, qr/ARRAY/, 'TabGroup names must be ARRAY');

    my $pb = EulaReport::Node::PageBreak->new();
    ok($pb->is_leaf, 'PageBreak is leaf');
    is($pb->child_count, 0, 'PageBreak no children');
};

done_testing;
