use strict;
use warnings;
use Test::More;
use FindBin qw($Bin);
use lib "$Bin/../../lib";
use Eula::DIR;
use File::Temp qw(tempdir);
use Cwd qw(getcwd);

# Test new and init
subtest 'new and init' => sub {
    my $tmp_dir = tempdir(CLEANUP => 1);
    
    my $dir = Eula::DIR->new({wkdir => $tmp_dir, name => 'test'});
    ok(defined $dir, 'DIR object created');
    is($dir->{_name}, 'test', 'name is set correctly');
    like($dir->{_path}, qr/test$/, 'path ends with name');
    is($dir->path(), "$tmp_dir/test", 'path is set correctly');
    is($dir->parent(), undef, 'parent is undef for new DIR');
};

# Test add
subtest 'add' => sub {
    local $Eula::DIR::Ordered = 0;
    my $tmp_dir = tempdir(CLEANUP => 1);
    
    my $dir = Eula::DIR->new({wkdir => $tmp_dir, name => 'root', mkdir => 0});
    $dir->mkdir();

    my $children_names = ["child1", "child2"];

    $dir->add($children_names, {mkdir => 1});
    is(scalar @{$dir->{_child_names}}, @{$children_names}, 'two children added');
    foreach (@$children_names) {
        ok(exists $dir->{_child}{$_}, "$_ exists");
        ok(-d "$tmp_dir/root/$_", "$_ directory created");
    }

    push @$children_names, 'child3';
    $dir->add('child3', {mkdir => 1});
    is(scalar @{$dir->{_child_names}}, @{$children_names}, 'third child added');
    
    $dir->add($children_names->[0], {mkdir => 0});
    is(scalar @{$dir->{_child_names}}, @{$children_names}, 'duplicate child not added');
};  

# Test add with ordered
subtest 'add with ordered' => sub {
    my $tmp_dir = tempdir(CLEANUP => 1);
    
    my $dir = Eula::DIR->new({wkdir => $tmp_dir, name => 'root', mkdir => 0});
    $dir->mkdir();
    
    $dir->add(['a', 'b', 'c'], {mkdir => 1, ordered => 1});
    
    my $child_a = $dir->get('a');
    is($child_a->{_index}, '1.', 'first child has index 1.');
    like($child_a->{_path}, qr/1\.a$/, 'first child path has index prefix');
    
    my $child_b = $dir->get('b');
    is($child_b->{_index}, '2.', 'second child has index 2.');
    
    my $child_c = $dir->get('c');
    is($child_c->{_index}, '3.', 'third child has index 3.');
};

# Test get
subtest 'get' => sub {
    my $tmp_dir = tempdir(CLEANUP => 1);
    
    my $dir = Eula::DIR->new({wkdir => $tmp_dir, name => 'root', mkdir => 0});
    $dir->mkdir();
    $dir->add(['x', 'y'], {mkdir => 0});
    
    my $child = $dir->get('x');
    ok(defined $child, 'get returns child');
    is($child->{_name}, 'x', 'child has correct name');
    
    my $nonexistent = $dir->get('nonexistent');
    is($nonexistent, undef, 'get returns undef for nonexistent child');
};

# Test path
subtest 'path' => sub {
    my $tmp_dir = tempdir(CLEANUP => 1);
    
    my $dir = Eula::DIR->new({wkdir => $tmp_dir, name => 'root', mkdir => 0});
    $dir->mkdir();
    $dir->add('subdir', {mkdir => 0});
    
    my $root_path = $dir->path();
    like($root_path, qr/root$/, 'path returns root path');
    
    my $subdir_path = $dir->path('subdir');
    like($subdir_path, qr/subdir$/, 'path returns child path');
};

# Test parent
subtest 'parent' => sub {
    my $tmp_dir = tempdir(CLEANUP => 1);
    
    my $dir = Eula::DIR->new({wkdir => $tmp_dir, name => 'root', mkdir => 0});
    $dir->mkdir();
    $dir->add('child', {mkdir => 0});
    
    my $child = $dir->get('child');
    my $parent = $child->parent();
    ok(defined $parent, 'child has parent');
    is($parent->{_name}, 'root', 'parent has correct name');
    is($parent->{_path}, "$tmp_dir/root", 'parent has correct path');
};

# Test fd with BFS
subtest 'fd with BFS' => sub {
    local $Eula::DIR::TraversalMethod = 'BFS';
    
    my $tmp_dir = tempdir(CLEANUP => 1);
    
    my $dir = Eula::DIR->new({wkdir => $tmp_dir, name => 'root', mkdir => 0});
    $dir->mkdir();
    $dir->add('level1', {mkdir => 0});
    
    my $level1 = $dir->get('level1');
    $level1->add('level2', {mkdir => 0});
    
    my $self = $dir->fd('.');
    is($self->{_name}, 'root', 'fd . returns self');
    
    my $found_level1 = $dir->fd('level1');
    is($found_level1->{_name}, 'level1', 'fd finds level1');
    
    my $found_level2 = $dir->fd('level2');
    is($found_level2->{_name}, 'level2', 'fd finds level2 in BFS');
};

# Test fd with DFS
subtest 'fd with DFS' => sub {
    local $Eula::DIR::TraversalMethod = 'DFS';
    
    my $tmp_dir = tempdir(CLEANUP => 1);
    
    my $dir = Eula::DIR->new({wkdir => $tmp_dir, name => 'root', mkdir => 0});
    $dir->mkdir();
    $dir->add('level1', {mkdir => 0});
    
    my $level1 = $dir->get('level1');
    $level1->add('level2', {mkdir => 0});
    
    my $found_level2 = $dir->fd('level2');
    is($found_level2->{_name}, 'level2', 'fd finds level2 in DFS');
};

# Test mkdir recursive
subtest 'mkdir recursive' => sub {
    local $Eula::DIR::Ordered = 0;
    my $tmp_dir = tempdir(CLEANUP => 1);
    
    my $dir = Eula::DIR->new({wkdir => $tmp_dir, name => 'root', mkdir => 0});
    $dir->mkdir();
    $dir->add('child1', {mkdir => 0});
    
    my $child1 = $dir->get('child1');
    $child1->add('grandchild', {mkdir => 0});
    
    $dir->mkdir({recursive => 1});
    
    ok(-d "$tmp_dir/root", 'root directory created');
    ok(-d "$tmp_dir/root/child1", 'child1 directory created');
    ok(-d "$tmp_dir/root/child1/grandchild", 'grandchild directory created');
};
# Test new with path option
subtest 'new with path option' => sub {
    my $tmp_dir = tempdir(CLEANUP => 1);
    my $path = "$tmp_dir/abs_root";

    my $dir = Eula::DIR->new({path => $path});
    ok(defined $dir, 'DIR object created from path');
    is($dir->{_name}, 'abs_root', 'name derived from path basename');
    is($dir->{_path}, $path, 'path used directly');
};

# Test new with no args
subtest 'new with no opts' => sub {
    my $dir = Eula::DIR->new();
    ok(defined $dir, 'new() with no args does not die');
    ok(defined $dir->{_path}, 'has a path');
    ok(defined $dir->{_name}, 'has a name');
};

# Test children and child_names
subtest 'children and child_names' => sub {
    my $tmp_dir = tempdir(CLEANUP => 1);

    my $dir = Eula::DIR->new({wkdir => $tmp_dir, name => 'root', mkdir => 0});
    $dir->add(['a', 'b'], {mkdir => 0});

    is_deeply([$dir->child_names()], ['a', 'b'], 'child_names in insertion order');

    my @children = $dir->children();
    is(scalar @children, 2, 'children returns two nodes');
    is($children[0]->{_name}, 'a', 'first child is a');
    is($children[1]->{_name}, 'b', 'second child is b');

    my $empty = Eula::DIR->new({wkdir => $tmp_dir, name => 'e', mkdir => 0});
    is_deeply([$empty->child_names()], [], 'empty dir has no child names');
    is_deeply([$empty->children()], [], 'empty dir has no children');
};

# Test add without opts (uses package defaults)
subtest 'add without opts' => sub {
    my $tmp_dir = tempdir(CLEANUP => 1);

    local $Eula::DIR::Mkdir = 0;

    my $dir = Eula::DIR->new({wkdir => $tmp_dir, name => 'root', mkdir => 0});
    $dir->add('x');
    ok(defined $dir->get('x'), 'add without opts works');
};

# Test dump
subtest 'dump' => sub {
    local $Eula::DIR::Ordered = 0;
    my $tmp_dir = tempdir(CLEANUP => 1);

    my $dir = Eula::DIR->new({wkdir => $tmp_dir, name => 'root', mkdir => 0});
    $dir->add('child1', {mkdir => 0});
    my $child1 = $dir->get('child1');
    $child1->add('grandchild', {mkdir => 0});

    my $out = $dir->dump();

    my $root_line = sprintf qq{'root' : '%s'}, "$tmp_dir/root";
    like($out, qr/\Q$root_line\E/, 'dump contains root line');

    my $child_line = sprintf qq{'child1' : '%s'}, "$tmp_dir/root/child1";
    like($out, qr/\Q$child_line\E/, 'dump contains child1 line');

    my $grand_line = sprintf qq{'grandchild' : '%s'}, "$tmp_dir/root/child1/grandchild";
    like($out, qr/\Q$grand_line\E/, 'dump contains grandchild line');
};

# Test rel
subtest 'rel' => sub {
    local $Eula::DIR::Ordered = 0;
    my $tmp_dir = tempdir(CLEANUP => 1);

    my $dir = Eula::DIR->new({wkdir => $tmp_dir, name => 'root', mkdir => 0});
    $dir->add('child1', {mkdir => 0});
    my $child = $dir->get('child1');
    $child->add('grandchild', {mkdir => 0});
    my $gc = $child->get('grandchild');

    is($child->rel(), 'child1', 'rel defaults to root base');
    is($gc->rel(), 'child1/grandchild', 'rel for nested node');
    is($gc->rel($tmp_dir), 'root/child1/grandchild', 'rel with explicit base');
};

# Test multi-level fd / path chain
subtest 'multi-level fd and path' => sub {
    my $tmp_dir = tempdir(CLEANUP => 1);

    my $dir = Eula::DIR->new({wkdir => $tmp_dir, name => 'root', mkdir => 0});
    $dir->add('child1', {mkdir => 0});
    my $child = $dir->get('child1');
    $child->add('grandchild', {mkdir => 0});
    my $gc = $child->get('grandchild');

    my $found = $dir->fd('child1', 'grandchild');
    is($found->{_name}, 'grandchild', 'fd multi-level chain');

    my $p = $dir->path('child1', 'grandchild');
    is($p, $gc->{_path}, 'path multi-level chain');

    my $found2 = $dir->fd('grandchild', {method => 'DFS'});
    is($found2->{_name}, 'grandchild', 'fd with opts hashref');

    is($dir->fd()->{_name}, 'root', 'fd with no args returns self');
};

# Test rebase
subtest 'rebase' => sub {
    local $Eula::DIR::Ordered = 0;
    my $tmp_dir = tempdir(CLEANUP => 1);

    my $dir = Eula::DIR->new({wkdir => $tmp_dir, name => 'root', mkdir => 0});
    $dir->add('child1', {mkdir => 0});
    my $child = $dir->get('child1');
    $child->add('grandchild', {mkdir => 0});

    my $new_base = "$tmp_dir/new_root";
    my $ret = $dir->rebase($new_base);

    is($ret, $dir, 'rebase returns self for chaining');
    is($dir->{_path}, $new_base, 'root path rebased');
    is($child->{_path}, "$new_base/child1", 'child path rebased');
    is($child->get('grandchild')->{_path}, "$new_base/child1/grandchild", 'grandchild path rebased');
    is($child->rel(), 'child1', 'rel still works after rebase');
    is($dir->path('child1', 'grandchild'), "$new_base/child1/grandchild", 'path chain after rebase');
};

# Test tmp
subtest 'tmp' => sub {
    local $Eula::DIR::Ordered = 0;
    my $tmp_dir = tempdir(CLEANUP => 1);

    my $dir = Eula::DIR->new({wkdir => $tmp_dir, name => 'root', mkdir => 0});
    $dir->add('child1', {mkdir => 0});
    my $child = $dir->get('child1');

    local $Eula::DIR::Mkdir = 0;
    is($child->tmp(), "$tmp_dir/root/child1", 'tmp defaults to root rel');
    is($child->tmp("$tmp_dir/tmp_root"), "$tmp_dir/tmp_root/child1", 'tmp with explicit tmp root');

    my $dir2 = Eula::DIR->new({wkdir => $tmp_dir, name => 'root2', mkdir => 0});
    $dir2->add('child1', {mkdir => 0});
    local $Eula::DIR::Mkdir = 1;
    my $p = $dir2->get('child1')->tmp("$tmp_dir/tmp_root2");
    ok(-d $p, 'tmp creates directory when Mkdir on');
};

done_testing();
