副：V-1292k
枝：v/1292k-0101
先に見た物：#1292 の本文と投稿 8279560440（語「ビットで同じ」と「違い 0」の報告を、照らしの前に見た）

# #1292：流し直しの語「ビットで同じ」の確かめ

## 結論：成る

紙の 7.2 の線と照らし 1〜6 のとおりに、「ビットで同じ」が出る。直しを求める指摘は無い。照らし 6 の「替えも足しも無い」だけは、読んだだけ。

## 読んだ版

- 紙の場所 `design/checks/1292_nagashinaoshi/`：commit `4a87c5c034ebe3703d565bf751d6d506dc27aa16`
- 7 節の固定：`0eaca0626d20f4c619ea20865e669bc4f5174de0`
- 走りの版：`7b53d4572e6d6eeab5b2afc6b66b8a6938dfadb9`（`run980.py` の記録の行を作る所だけ）

## 固定の後の替わり（`git diff`）

| commit（時刻は UTC の committer の時刻） | 替わった物 |
| --- | --- |
| `b333f6cd` 10:24:53 | `kurabe.py` の `except` を `Exception` に広げ、順 1 に「`paused`・`resumed` の行が無く」を足した。7.2 の順 1 の字、試し 2 行、7.8 |
| `2f928309` 10:25:45 | 相手の一覧 `moto_sha256.txt`、`okoshi.md` |
| `4a87c5c0` 11:06:52 | 9 節の追記だけ |

- 流し直しの `env.json` の時刻は 10:25:54。上の 2 つの固定は、その前の時刻で commit されている。push の時刻は見ていない。
- 使われた `kurabe.py` と一覧の SHA-256 は、9 節の字（`0220202d…`・`b8f55a3b…`）と同じ。
- 線の数 `1e-10`、語 4 つ、除く名の並びは替わっていない。
- 順 1 の条件は固定の後に足されている（7.8 の「線・語・命令は替えていない」より、正しくは「順 1 の条件を 1 つ足した」）。`died` と `resumed` が両方在る時を「線の外」から「読めない」へ移すだけで、今回の記録には `died` も `resumed` も無く、語に効かない。

## 字の照らし

- `kurabe.py` と 7.2：照らし 1〜5、除く名、乙の 4 つ（`CQ` は `lines` と同じ行に在るので比べられている）、線①〜④、語の順は合う。照らし 6 は、紙の字のとおり台本の外。
- 投稿 8279560440 と 9 節：語、違ったファイル 0、記録の欄 0、差の最大 0、320 歩、版、予約 .6 に対し約 .67 は合う。
- 9 節には `kurabe.py` の出力そのもの（`terashi` などの欄）が写されていない。出力の字と 9 節の照らしはしていない。

## 自分の手の照らし（値は出していない）

| 照らし | 結果 |
| --- | --- |
| 1：元の 643 ファイルの SHA-256 と一覧 | 名の組は期待の 643 と同じ。`sha256sum -c` は外れ 0。元の `log` の値は `74a6e520…` |
| 2：`env.json` | 両方同じ（生のバイトも同じ） |
| 3：`done` の行 | 両方に 1 行。`died`・`paused`・`resumed` の行は無い |
| 4：`head` | `start_sha256` も含めて同じ（版のファイルの SHA-256 の一覧を含む） |
| 5：状態のファイルの名 | 両方 641 で同じ |
| 甲：npz の中の配列の部分 | 641 ファイル・1,923 の配列（型と形の頭を含む `.npy` の全体）の SHA-256 が全部同じ。`s_*` は `c1`・`cells`・`y1`、`st_*` は `cm`・`t`・`ym` |
| 乙：`log` | 除く名を落とした全部の行が同じ。`rec` は k = 0〜320 が順に 1 度ずつ。`E_next` も同じ |
| 6：木 | 今の `HEAD` は走りの版と同じ。走りの前後の「替えも足しも無い」は 9 節を読んだだけ |

- `t` の配列は 7.2 の甲の「ほかの名が在ればそれも」に当たる。これも同じだった。
- 数は JSON を浮動小数に直さず、書かれた字のまま比べた（`NaN` も字で）。
- 落とした欄の数は両方同じ：`rec` の `step_secs`・`step_cpu`・`rss_GB`・`secs`・`kn.secs`・`kn.cpu`・`kn.rss_up_GB` が各 320、終わりの行の `secs`・`cpu`・`peak_GB` が各 1。

## 予約を超えた事

約 .67 コア時間は、台帳の予約 .6（3 節・7.4・7.6 の字）と 1 節の見込み約 .30 を超えただけで、票の上限（6 コア時間・5 GB、走り 1 本・1 回）と 7.1 の手止め 120 分には当たらない。

費用の欄で、元の `cpu` は 1,076.65 秒、流し直しは 2,423.40 秒（約 2.25 倍）。最大メモリはどちらも約 .90 GB。遅い訳は調べていない。

## 台本と命令

全部、台帳の `run V-1292k-<秒> 0.5 1 --` を通した。`<元>`・`<新>` は紙の 4 節・`okoshi.md` の置き場。置き場には書いていない。

- 渡しの形の `unzip` と `jq` は、この環境に無かった。1 回目は照らし 1 と 5 だけが出て、甲と乙は空だった（空どうしのハッシュが一致する形になったので、捨てた）。甲・乙・2・3・4 は `perl` でやり直した。python は自分では使っていない。
- 照らし 1：`git show 4a87c5c0…:design/checks/1292_nagashinaoshi/moto_sha256.txt` を、`<元>` の中の `sha256sum -c --quiet -` に渡す。名の組は、一覧の 2 列目を並べた物と、期待の 643 の名を比べた。
- 照らし 5：`ls` の出力を `s_`・`st_` の名に絞り、両方を比べた。
- 甲・乙・2〜4 の台本：

```perl
use strict; use warnings;
use IO::Uncompress::Unzip qw($UnzipError); use Digest::SHA qw(sha256_hex); use JSON::PP;
my ($M,$N,$R)=(@ARGV[0,1],"S0_h_24_1");   # <元> <新>
sub members { my ($p)=@_; my $z=IO::Uncompress::Unzip->new($p) or die "open fail\n"; my %h; my $st=1;
  while($st>0){ my $name=$z->getHeaderInfo->{Name}; my $d=""; my $b; my $r;
    while(($r=$z->read($b))>0){$d.=$b} die "read fail\n" if $r<0;
    die "not npy\n" unless substr($d,0,6) eq "\x93NUMPY"; die "dup\n" if exists $h{$name};
    $h{$name}=sha256_hex($d); $st=$z->nextStream; }
  die "stream fail\n" if $st<0; return \%h; }
my ($n,$d,$e,%sets)=(0,0,0);
my @files=((map {sprintf "s_%03d.npz",$_} 0..320),(map {sprintf "st_%03d.npz",$_} 1..320));
for my $f (@files){ my ($a,$b); unless(eval{$a=members("$M/$R/$f"); $b=members("$N/$R/$f"); 1}){$e++; next}
  my $ka=join(",",sort keys %$a); my $kb=join(",",sort keys %$b); my ($pre)=$f=~/^(s|st)_/; $sets{"$pre:$ka"}++;
  if($ka ne $kb){$d++; next} for my $k (keys %$a){ $n++; $d++ if $a->{$k} ne $b->{$k} } }
print "npz files ",scalar(@files)," members $n differ $d errors $e\n";
print "  set $_ x$sets{$_}\n" for sort keys %sets;
my $js=JSON::PP->new->canonical(1);
# 数と NaN・Infinity は、字のまま文字列にしてから読む
sub lit { my ($s)=@_; $s=~s/("(?:\\.|[^"\\])*")|(-?Infinity|NaN|-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)/defined $1 ? $1 : "\"#$2\""/ge; return $js->decode($s) }
sub h16 { substr(sha256_hex($_[0]),0,16) }
my @res;
for my $p (["moto",$M],["shin",$N]){ my ($who,$dir)=@$p; my (%kind,%txt,@k,%nuita,$cost);
  open my $fh,"<","$dir/$R/log" or die "log\n";
  while(my $line=<$fh>){ my $q=lit($line); my ($t)=grep {exists $q->{$_}} qw(head lines rec done died paused resumed);
    $t//="other"; $kind{$t}++; $kind{paused}++ if $t ne "paused" && exists $q->{paused};
    if($t eq "rec"){ my $r=$q->{rec}; (my $k=$r->{k})=~s/^#//; push @k,$k;
      for (qw(step_secs step_cpu rss_GB secs)){ $nuita{"rec.$_"}++ if exists $r->{$_}; delete $r->{$_} }
      if(ref($r->{kn}) eq "HASH"){ for (qw(secs cpu rss_up_GB)){ $nuita{"rec.kn.$_"}++ if exists $r->{kn}{$_}; delete $r->{kn}{$_} } } }
    if($t eq "done"){ $cost=join(" ",map {"$_=".substr($q->{$_},1)} qw(secs cpu peak_GB));
      $nuita{"done.$_"}++ for grep {exists $q->{$_}} qw(secs cpu peak_GB); delete @{$q}{qw(secs cpu peak_GB)};
      $txt{E_next}=$js->encode([$q->{E_next}]) }
    my $c=$js->encode($q)."\n"; $txt{all}.=$c; $txt{$t}.=$c; }
  open my $eh,"<","$dir/$R.run980.env.json" or die "env\n"; local $/; my $env=<$eh>; my $envc=$js->encode(lit($env));
  print "[$who] kinds ",join(" ",map {"$_=$kind{$_}"} sort keys %kind),"\n";
  print "  rec k 0..320 once in order: ",("@k" eq join(" ",0..320)?"yes":"NO"),"\n";
  print "  hashes ",join(" ",map {"$_=".h16($txt{$_}//"")} qw(all head lines rec done E_next))," env=",h16($envc),"\n";
  print "  removed ",join(" ",map {"$_:$nuita{$_}"} sort keys %nuita),"\n";
  print "  cost $cost\n"; push @res,\%txt; }
print "log stripped equal: ",($res[0]{all} eq $res[1]{all}?"yes":"NO"),"\n";
```

実際に打った形は、同じ台本を `perl -e` で渡し、置き場を台本の中に書いた物。非有限の欄の名を数える行も在ったが、結果に使わないので上では省いた。

## 確かめた所と、読んだだけの所

- 確かめた：固定の後の差分、`kurabe.py` と 7.2 の字、上の表の照らし 1〜5・甲・乙、木の `HEAD`、使われた台本と一覧の SHA-256。
- 読んだだけ：照らし 6 の前後の状態、起こしが 1 回だけだった事、台帳の予約の記録。ファイルの時刻の差（`env.json` から `s_320` まで）は、9 節の 2,424 秒と合う。

## 言えない事

- 値が正しい事。ほかの走り・格子・組・機械で同じ語になる事。
- 公開の物だけで同じ状態が照らせる事（相手の状態と記録は公開に無い。紙の 5 節・7.3 の字のとおり）。
- 主が実際に打った `kurabe.py` の出力の字（この副は出力の控えを見ていない）。
