package EulaReport::Node::Image;

use strict;
use warnings;

use parent 'EulaReport::Node';

use Eula::Utils::DEBUG qw(stop);

#===============================================================================
#  EulaReport::Node::Image — 单张图片（叶子节点）
#
#  Required: -file, -caption
#  Optional:  -width (default 'auto'), -help, -class, -id
#===============================================================================

sub new {
    my ($class, %data) = @_;

    $class->_require_fields(\%data, qw(file caption));

    $data{width} //= 'auto';
    $data{help}  //= undef;
    $data{class} //= undef;
    $data{id}    //= undef;

    my $self = $class->SUPER::new(%data);
    $self->{_leaf} = 1;
    return $self;
}

#===============================================================================
#  EulaReport::Node::ImagePair — 两张并排图片（叶子节点）
#
#  Required: -file1, -caption1, -file2, -caption2
#  Optional:  -space (default 10, 中间间距百分比)
#             -help1, -help2, -help, -class, -id
#===============================================================================

package EulaReport::Node::ImagePair;

use strict;
use warnings;

use parent -norequire, 'EulaReport::Node';
use Eula::Utils::DEBUG qw(stop);

sub new {
    my ($class, %data) = @_;

    $class->_require_fields(\%data, qw(file1 caption1 file2 caption2));

    $data{space} //= 10;
    $data{help1} //= undef;
    $data{help2} //= undef;
    $data{help}  //= undef;
    $data{class} //= undef;
    $data{id}    //= undef;

    my $self = $class->SUPER::new(%data);
    $self->{_leaf} = 1;
    return $self;
}

#===============================================================================
#  EulaReport::Node::ImageGrid — 多图垂直标签页（叶子节点）
#
#  对应 old: imgs2html
#
#  Required: -files (ARRAY ref), -names (ARRAY ref)
#  Optional:  -descs (ARRAY ref), -caption, -note, -help, -class, -id
#===============================================================================

package EulaReport::Node::ImageGrid;

use strict;
use warnings;

use parent -norequire, 'EulaReport::Node';
use Eula::Utils::DEBUG qw(stop);

sub new {
    my ($class, %data) = @_;

    $class->_require_fields(\%data, qw(files names));
    stop("-files must be ARRAY ref")  unless ref $data{files} eq 'ARRAY';
    stop("-names must be ARRAY ref")  unless ref $data{names} eq 'ARRAY';
    stop("length of -files and -names must be equal")
        unless @{$data{files}} == @{$data{names}};

    $data{descs}   //= undef;
    $data{caption} //= '';
    $data{note}    //= '';
    $data{help}    //= undef;
    $data{class}   //= undef;
    $data{id}      //= undef;

    my $self = $class->SUPER::new(%data);
    $self->{_leaf} = 1;
    return $self;
}

#===============================================================================
#  EulaReport::Node::ImagePairGrid — 双列多图垂直标签页（叶子节点）
#
#  对应 old: imgs2html2
#
#  Required: -files1 (ARRAY ref), -files2 (ARRAY ref), -names (ARRAY ref)
#  Optional:  -descs1 (ARRAY ref), -descs2 (ARRAY ref),
#             -caption, -note, -help, -class, -id
#===============================================================================

package EulaReport::Node::ImagePairGrid;

use strict;
use warnings;

use parent -norequire, 'EulaReport::Node';
use Eula::Utils::DEBUG qw(stop);

sub new {
    my ($class, %data) = @_;

    $class->_require_fields(\%data, qw(files1 files2 names));
    stop("-files1 must be ARRAY ref") unless ref $data{files1} eq 'ARRAY';
    stop("-files2 must be ARRAY ref") unless ref $data{files2} eq 'ARRAY';
    stop("-names must be ARRAY ref")  unless ref $data{names} eq 'ARRAY';
    stop("-files1 and -names length mismatch")
        unless @{$data{files1}} == @{$data{names}};
    stop("-files2 and -names length mismatch")
        unless @{$data{files2}} == @{$data{names}};

    $data{descs1}  //= undef;
    $data{descs2}  //= undef;
    $data{caption} //= '';
    $data{note}    //= '';
    $data{help}    //= undef;
    $data{class}   //= undef;
    $data{id}      //= undef;

    my $self = $class->SUPER::new(%data);
    $self->{_leaf} = 1;
    return $self;
}

#===============================================================================
#  EulaReport::Node::ImageMatrix — 矩阵式图片展示（叶子节点）
#
#  对应 old: imgs2mtxhtml
#  外层水平标签（列名 colnames），内层垂直标签（行名 rownames）。
#
#  Required: -files (ARRAY ref of ARRAY refs), -rownames, -colnames
#  Optional:  -caption, -note, -help, -class, -id
#===============================================================================

package EulaReport::Node::ImageMatrix;

use strict;
use warnings;

use parent -norequire, 'EulaReport::Node';
use Eula::Utils::DEBUG qw(stop);

sub new {
    my ($class, %data) = @_;

    $class->_require_fields(\%data, qw(files rownames colnames));
    stop("-files must be ARRAY ref")   unless ref $data{files} eq 'ARRAY';
    stop("-rownames must be ARRAY ref") unless ref $data{rownames} eq 'ARRAY';
    stop("-colnames must be ARRAY ref") unless ref $data{colnames} eq 'ARRAY';

    $data{caption} //= '';
    $data{note}    //= '';
    $data{help}    //= undef;
    $data{class}   //= undef;
    $data{id}      //= undef;

    my $self = $class->SUPER::new(%data);
    $self->{_leaf} = 1;
    return $self;
}

#===============================================================================
#  EulaReport::Node::PlotGrid — 多图网格排列（叶子节点）
#
#  对应 old: plot_grid
#
#  Required: -files (ARRAY ref)
#  Optional:  -ncol, -nrow (自动计算), -byrow (default 1),
#             -caption, -class, -id
#===============================================================================

package EulaReport::Node::PlotGrid;

use strict;
use warnings;

use parent -norequire, 'EulaReport::Node';
use Eula::Utils::DEBUG qw(stop);

sub new {
    my ($class, %data) = @_;

    $class->_require_fields(\%data, qw(files));
    stop("-files must be ARRAY ref") unless ref $data{files} eq 'ARRAY';

    $data{byrow}   //= 1;
    $data{ncol}    //= undef;
    $data{nrow}    //= undef;
    $data{caption} //= '';
    $data{class}   //= undef;
    $data{id}      //= undef;

    my $self = $class->SUPER::new(%data);
    $self->{_leaf} = 1;
    return $self;
}

1;

__END__

=encoding utf8

=head1 NAME

EulaReport::Node::Image — 图片类节点族

=head1 SYNOPSIS

    use EulaReport::Node::Image;

    my $img = EulaReport::Node::Image->new(file => "p.png", caption => "图");
    my $pair = EulaReport::Node::ImagePair->new(
        file1 => "a.png", caption1 => "A",
        file2 => "b.png", caption2 => "B",
    );
    my $grid = EulaReport::Node::ImageGrid->new(
        files => ["a.png", "b.png"], names => ["A", "B"],
    );

=head1 DESCRIPTION

定义了六种图片展示节点：

=over 4

=item EulaReport::Node::Image

单张图片。必要字段: B<file>, B<caption>。

=item EulaReport::Node::ImagePair

两张并排图片。必要字段: B<file1>, B<caption1>, B<file2>, B<caption2>。

=item EulaReport::Node::ImageGrid

多图垂直标签页（对应旧 imgs2html）。必要字段: B<files>[], B<names>[]。

=item EulaReport::Node::ImagePairGrid

双列多图垂直标签页（对应旧 imgs2html2）。
必要字段: B<files1>[], B<files2>[], B<names>[]。

=item EulaReport::Node::ImageMatrix

矩阵式图片展示（对应旧 imgs2mtxhtml）。
外围水平标签 B<colnames>，内层垂直标签 B<rownames>。
必要字段: B<files>[][], B<rownames>[], B<colnames>[]。

=item EulaReport::Node::PlotGrid

多图网格排列（对应旧 plot_grid）。必要字段: B<files>[]。

=back

所有图片节点均为叶子节点。

可选字段（含默认值）:

    Image:       B<width> (默认 'auto'), B<help>, B<class>, B<id>
    ImagePair:   B<space> (默认 10), B<help1>, B<help2>, B<help>
    其余四类:    B<caption> / B<note> (默认 ''), B<help>, B<class>, B<id>
                 ImagePairGrid 另有 B<descs1> / B<descs2>
                 PlotGrid 另有 B<ncol> / B<nrow> (自动计算), B<byrow> (默认 1)
