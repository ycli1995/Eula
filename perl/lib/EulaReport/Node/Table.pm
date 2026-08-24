package EulaReport::Node::Table;

use strict;
use warnings;

use parent 'EulaReport::Node';

use Eula::Utils::DEBUG qw(stop);

#===============================================================================
#  EulaReport::Node::Table — 数据表格（叶子节点）
#
#  对应 old: tsv2html, matrix2html
#
#  Required: -file (文件路径) 或 -matrix (ARRAY ref of ARRAY refs)，二选一
#  Optional:  -caption, -header (default 1), -top (default 10),
#             -skip (default 0), -max_chars, -omits, -force,
#             -class (default 'func_table'), -width (default '100%'),
#             -help, -no_order
#===============================================================================

sub new {
    my ($class, %data) = @_;

    # -file 和 -matrix 至少需要一个
    unless ((exists $data{file} && defined $data{file})
            || (exists $data{matrix} && defined $data{matrix})) {
        stop("-file or -matrix is required for Table");
    }

    $data{header}    //= 1;
    $data{top}       //= 10;
    $data{skip}      //= 0;
    $data{max_chars} //= undef;
    $data{omits}     //= undef;
    $data{force}     //= 0;
    $data{class}     //= 'func_table';
    $data{width}     //= '100%';
    $data{caption}   //= undef;
    $data{help}      //= undef;
    $data{no_order}  //= 0;

    my $self = $class->SUPER::new(%data);
    $self->{_leaf} = 1;
    return $self;
}

#===============================================================================
#  EulaReport::Node::TableGroup — 多表格标签页组（叶子节点）
#
#  对应 old: tsvs2html
#
#  Required: -files (ARRAY ref), -names (ARRAY ref)
#  Optional:  -orientation (default 'horizontal', 可选 'vertical')
#             -caption, -note, -help, 以及其他 Table 字段会传递给每个子表格
#===============================================================================

package EulaReport::Node::TableGroup;

use strict;
use warnings;

use parent -norequire, 'EulaReport::Node';
use Eula::Utils::DEBUG qw(stop);

sub new {
    my ($class, %data) = @_;

    $class->_require_fields(\%data, qw(files names));
    stop("-files must be ARRAY ref") unless ref $data{files} eq 'ARRAY';
    stop("-names must be ARRAY ref") unless ref $data{names} eq 'ARRAY';
    stop("length of -files and -names must be equal")
        unless @{$data{files}} == @{$data{names}};

    $data{orientation} //= 'horizontal';
    $data{caption}     //= '';
    $data{note}        //= '';
    $data{help}        //= undef;

    my $self = $class->SUPER::new(%data);
    $self->{_leaf} = 1;
    return $self;
}

1;

__END__

=encoding utf8

=head1 NAME

EulaReport::Node::Table — 表格类节点族

=head1 SYNOPSIS

    use EulaReport::Node::Table;

    # 从文件加载
    my $t = EulaReport::Node::Table->new(file => "results/deg.tsv", top => 10);

    # 从内存矩阵加载
    my $tm = EulaReport::Node::Table->new(
        matrix => [['Gene', 'log2FC'], ['G1', '2.3']],
    );

    # 多表格标签页组
    my $tg = EulaReport::Node::TableGroup->new(
        files => ["a.tsv", "b.tsv"], names => ["A", "B"],
    );

=head1 DESCRIPTION

定义了两种表格节点：

=over 4

=item EulaReport::Node::Table

单张数据表格。可从文件（B<file>）或内存矩阵（B<matrix>）加载。
可选控制 TSV 解析行为: B<header>, B<top>, B<skip>, B<max_chars>, B<omits>, B<force>。
可选控制样式: B<class> (默认 func_table), B<width> (默认 100%)。

=item EulaReport::Node::TableGroup

多表格标签页组。必要字段: B<files>[], B<names>[]。
可选字段: B<orientation> (horizontal/vertical)。

=back

所有表格节点均为叶子节点。

可选字段（含默认值）:

    Table:      B<header> (默认 1), B<top> (默认 10), B<skip> (默认 0),
                B<max_chars>, B<omits>, B<force> (默认 0),
                B<class> (默认 'func_table'), B<width> (默认 '100%'),
                B<caption>, B<help>, B<no_order> (默认 0)
    TableGroup: B<orientation> (默认 'horizontal', 可选 'vertical'),
                B<caption> / B<note> (默认 '')
