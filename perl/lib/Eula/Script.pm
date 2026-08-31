package Eula::Script;

use strict;
use warnings;

use Eula::Utils::ReadWrite qw/read_shell write_shell/;
use Eula::Utils::DEBUG qw/check_ref stop/;

our $Version = '0.1';

sub new {
	my ($class, $opts) = @_;
	my $self = bless {}, $class;
	$self->init($opts);
	return $self;
}

sub init {
	my ($self, $opts) = @_;
	$opts //= {};

	stop('Eula::Script: <file> is required.') unless ($opts->{file});

	my $cmds = $opts->{cmds} // [];
	check_ref($cmds, 'ARRAY');

	$self->{_file} = $opts->{file};
	$self->{_cmds} = $cmds;
	$self->{_opts} = $opts->{opts} // {};

	$self->read() if ($opts->{read});

	return $self;
}

sub file {
	my ($self) = @_;
	return $self->{_file};
}

sub commands {
	my ($self) = @_;
	return $self->{_cmds};
}

# 从现有脚本文件读取命令。
# 复用 Eula::Utils::ReadWrite::read_shell：过滤 shebang / set -e / 注释 / 空行，
# 并应用 <opts>{skip_patterns}。
sub read {
	my ($self) = @_;
	$self->{_cmds} = read_shell($self->{_file}, $self->{_opts});
	return $self->{_cmds};
}

# 写出脚本文件（含 shebang 与 set -e）。
# 复用 Eula::Utils::ReadWrite::write_shell，<opts>{skip_patterns} 一并生效。
sub write {
	my ($self) = @_;
	write_shell($self->{_file}, $self->{_cmds}, $self->{_opts});
	return $self;
}

1;
