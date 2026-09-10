use strict;
use warnings;
use Test::More;
use FindBin qw($Bin);
use lib "$Bin/../../../lib";
use Eula::Utils::PATH;
use File::Temp qw(tempdir);
use Cwd qw(abs_path);

# Test real_path
subtest 'real_path' => sub {
    my $abs_path = abs_path($Bin);
    my $nonexistent = '/nonexistent/path/that/does/not/exist';

    my $tmp_dir = tempdir(CLEANUP => 1);
    my $tmp_file = "$tmp_dir/test_file.txt";
    open my $fh, '>', $tmp_file or die;
    close $fh;

    my @cases = (
        [$Bin,         undef,            $abs_path,           'real_path returns absolute path for existing directory'],
        [$nonexistent, undef,            $nonexistent,        'real_path returns original path for non-existent path'],
        ["$Bin/",      undef,            $abs_path,           'real_path removes trailing slashes'],
        [$Bin,         {must_work => 1}, $abs_path,           'real_path works with must_work=1 for existing path'],
        [$tmp_file,    undef,            abs_path($tmp_file), 'real_path returns absolute path for existing file'],
    );

    foreach my $case (@cases) {
        my ($path, $opts, $expected, $desc) = @{$case};
        is(real_path($path, $opts), $expected, $desc);
    }

    eval { real_path($nonexistent, {must_work => 1}); };
    like($@, qr/No such file or directory/, 'real_path dies when must_work=1 and path does not exist');
};

# Test rm_paths
subtest 'rm_paths' => sub {
    my $tmp_dir = tempdir(CLEANUP => 1);

    my $tmp_file = "$tmp_dir/test_to_remove.txt";
    open my $fh, '>', $tmp_file or die;
    close $fh;
    ok(-e $tmp_file, 'test file exists before rm_paths');

    rm_paths($tmp_file);
    ok(!-e $tmp_file, 'rm_paths removes file');

    my $tmp_dir2 = tempdir(CLEANUP => 1);
    my @files;
    for my $i (1 .. 3) {
        my $file = "$tmp_dir2/file_$i.txt";
        open my $fh, '>', $file or die;
        close $fh;
        push @files, $file;
    }
    my $count_before = scalar(grep { -e $_ } @files);
    is($count_before, 3, '3 test files exist before rm_paths');

    rm_paths("$tmp_dir2/*");
    my $count_after = scalar(grep { -e $_ } @files);
    is($count_after, 0, 'rm_paths with glob removes all files in dir');

    my $tmp_dir3 = tempdir(CLEANUP => 1);
    ok(-e $tmp_dir3, 'temp directory exists before rm_paths');

    rm_paths($tmp_dir3);
    ok(!-e $tmp_dir3, 'rm_paths removes directory');
};

# Test cp_paths
subtest 'cp_paths' => sub {
    my $tmp_dir = tempdir(CLEANUP => 1);

    my $src_file = "$tmp_dir/source.txt";
    open my $fh, '>', $src_file or die;
    print $fh "test content\n";
    close $fh;

    my $dst_file = "$tmp_dir/destination.txt";
    cp_paths($src_file, $dst_file);
    ok(-e $dst_file, 'cp_paths copies file');

    open $fh, '<', $dst_file or die;
    my $content = <$fh>;
    close $fh;
    is($content, "test content\n", 'cp_paths preserves file content');

    my $src_dir = "$tmp_dir/source_dir";
    mkdir $src_dir;
    open $fh, '>', "$src_dir/file1.txt" or die;
    print $fh "file1\n";
    close $fh;
    open $fh, '>', "$src_dir/file2.txt" or die;
    print $fh "file2\n";
    close $fh;

    my $dst_dir = "$tmp_dir/destination_dir";
    cp_paths($src_dir, $dst_dir);
    ok(-d $dst_dir, 'cp_paths copies directory');
    ok(-e "$dst_dir/file1.txt", 'cp_paths copies files in directory');
    ok(-e "$dst_dir/file2.txt", 'cp_paths copies all files in directory');

    my $new_dir = "$tmp_dir/new_dir";
    cp_paths($src_file, "$new_dir/new_file.txt");
    ok(-e "$new_dir/new_file.txt", 'cp_paths creates parent directories');
};

# Test empty_dir
subtest 'empty_dir' => sub {
    my $tmp_dir = tempdir(CLEANUP => 1);

    my $empty_dir = "$tmp_dir/empty";
    mkdir $empty_dir;
    is(empty_dir($empty_dir), 1, 'empty_dir returns 1 for empty directory');

    my $non_empty_dir = "$tmp_dir/non_empty";
    mkdir $non_empty_dir;
    open my $fh, '>', "$non_empty_dir/file.txt" or die;
    close $fh;
    is(empty_dir($non_empty_dir), 0, 'empty_dir returns 0 for non-empty directory');

    my $has_subdir = "$tmp_dir/has_subdir";
    mkdir $has_subdir;
    mkdir "$has_subdir/sub";
    is(empty_dir($has_subdir), 0, 'empty_dir returns 0 for directory with subdir');

    my $nonexistent = "$tmp_dir/nonexistent";
    eval { empty_dir($nonexistent); };
    like($@, qr/Cannot open directory/, 'empty_dir dies for non-existent directory');
};

# Test find_paths
subtest 'find_paths' => sub {
    my $tmp_dir = tempdir(CLEANUP => 1);

    # Create test directory structure
    my $data_dir = "$tmp_dir/data";
    mkdir $data_dir;
    mkdir "$data_dir/sub1";
    mkdir "$data_dir/sub2";

    # Create files
    open my $fh, '>', "$data_dir/file_a.txt" or die; close $fh;
    open $fh, '>', "$data_dir/file_b.txt" or die; close $fh;
    open $fh, '>', "$data_dir/data_a.csv" or die; close $fh;
    open $fh, '>', "$data_dir/sub1/nested_a.txt" or die; close $fh;
    open $fh, '>', "$data_dir/sub1/nested_b.log" or die; close $fh;
    open $fh, '>', "$data_dir/sub2/other.txt" or die; close $fh;

    my @cases = (
        [qr/^sub/, undef, [qw(sub1 sub2)], 'find_paths non-recursive matches directories'],
        [qr/\.txt$/, {files_only => 1}, [qw(file_a.txt file_b.txt)], 'find_paths files_only filters out directories'],
        [qr/\.txt$/, {recursive => 1}, [qw(file_a.txt file_b.txt sub1/nested_a.txt sub2/other.txt)], 'find_paths recursive finds nested files'],
        [qr/nested/, {recursive => 1, files_only => 1}, [qw(sub1/nested_a.txt sub1/nested_b.log)], 'find_paths recursive + files_only finds only nested files'],
        [qr/nonexistent/, undef, [], 'find_paths returns empty array when no matches'],
    );

    foreach my $case (@cases) {
        my ($pattern, $opts, $expected, $desc) = @{$case};
        is_deeply(
            find_paths($data_dir, $pattern, $opts),
            [map { "$data_dir/$_" } sort @{$expected}],
            $desc
        );
    }

    eval { find_paths("$tmp_dir/nonexistent", qr/.*/); };
    like($@, qr/No such file or directory/, 'find_paths dies on non-existent directory');
};

done_testing();
