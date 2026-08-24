package EulaReport::Node::Description;

use strict;
use warnings;

use parent 'EulaReport::Node';

use Eula::Utils::DEBUG qw(stop);

#===============================================================================
#  EulaReport::Node::Description — 段落文本（叶子节点）
#
#  对应 old: desc
#
#  Required: -text
#  Optional:  -pre (0/1, 是否用 <pre> 包裹), -class, -help, -id
#===============================================================================

sub new {
    my ($class, %data) = @_;

    $class->_require_fields(\%data, qw(text));

    $data{pre}   //= 0;
    $data{class} //= undef;
    $data{help}  //= undef;
    $data{id}    //= undef;

    my $self = $class->SUPER::new(%data);
    $self->{_leaf} = 1;
    return $self;
}

#===============================================================================
#  EulaReport::Node::FileList — 文件链接列表（叶子节点）
#
#  对应 old: files2list
#
#  Required: -files (ARRAY ref), -descriptions (ARRAY ref)
#  Optional:  -short_dir (0/1, 是否只显示文件名), -class
#===============================================================================

package EulaReport::Node::FileList;

use strict;
use warnings;

use parent -norequire, 'EulaReport::Node';
use Eula::Utils::DEBUG qw(stop);

sub new {
    my ($class, %data) = @_;

    $class->_require_fields(\%data, qw(files descriptions));
    stop("-files must be ARRAY ref")        unless ref $data{files} eq 'ARRAY';
    stop("-descriptions must be ARRAY ref") unless ref $data{descriptions} eq 'ARRAY';
    stop("length of -files and -descriptions must be equal")
        unless @{$data{files}} == @{$data{descriptions}};

    $data{short_dir} //= 0;
    $data{class}     //= undef;

    my $self = $class->SUPER::new(%data);
    $self->{_leaf} = 1;
    return $self;
}

1;

__END__

=encoding utf8

=head1 NAME

EulaReport::Node::Text — 文本类节点族

=head1 SYNOPSIS

    use EulaReport::Node::Text;

    my $desc = EulaReport::Node::Description->new(text => "段落文本");
    my $code = EulaReport::Node::Description->new(
        text => "my \$x = 1;", pre => 1,
    );

    my $list = EulaReport::Node::FileList->new(
        files        => ["results/a.xls", "results/b.xls"],
        descriptions => ["结果 A", "结果 B"],
    );

=head1 DESCRIPTION

定义了两种文本内容节点：

=over 4

=item EulaReport::Node::Description

段落文本。必要字段: B<text>。
可选字段: B<pre> (是否等宽预格式化), B<class>, B<help>。

=item EulaReport::Node::FileList

文件链接列表。必要字段: B<files>[], B<descriptions>[]。
可选字段: B<short_dir> (只显示文件名)。

=back

均为叶子节点。

可选字段（含默认值）:

    Description: B<pre> (0/1, 默认 0), B<class>, B<help>, B<id>
    FileList:    B<short_dir> (默认 0, 只显示文件名), B<class>
