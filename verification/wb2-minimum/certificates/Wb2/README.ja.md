# L112.03–L112.14 の極値性: 入力、実行、検査

[English](README.md)

**これは公開された証明ではありません。** 12 個の格子 L112.03–L112.14（型 W_b²）の最小値が 10 であるという主張の裏づけとなる材料です。入力、列挙器、実行の記録、それらを結びつける検査を収めます。何を確かめ、何を確かめないか:

- 各格子の極値性は、第 5 章の補題 5.7 により、56 次元の格子 B₀ のベクトルについての 5 つの命題 hN, hT1, hT2, hT3, hC に帰着します（[theorem_code_map.md](theorem_code_map.md)）。この還元は Lean で形式化してあり（`lean/`）、5 つの命題は仮定として扱います。
- 5 つの命題は、列挙器のモード T, N, C による網羅的な列挙から得たものです。ここにある出力は**プログラムが出力したものの記録であって、証明書ではありません**。実行が訪問すべきベクトルをすべて訪問することは付録 §A.3（[../../paper/wb2-extremality.pdf](../../paper/wb2-extremality.pdf)）で手書きの証明を与えていますが、その証明は人による査読を受けていません。
- ここでの検査（`code/verify/v5_wb2_links.py`）は、記録・入力・Lean のデータが整合することを確かめます。列挙は繰り返しません。5 つの命題を独立に確かめるには、列挙をやり直す（この列挙器で約 51 CPU 時間）か、列挙の完全性を証明する必要があります。

## ファイル

パスはこのディレクトリからの相対パスです。Release 資産（109.3 MB）は `bash code/verify/fetch.sh` で `assets/` に取得します。一覧と sha256 は [assets.SHA256SUMS](assets.SHA256SUMS) にあります。

| パス | 内容 |
|---|---|
| `inputs/T116.in` | T の実行の基底での B₀ の Gram 行列 G_T と類写像 P（56 × 8）。モード T が読む |
| `inputs/Mprime.in` | M′ = 29·B₀^# の Gram 行列、M′ の基底 NN、形式 b。モード N, C が読む |
| `inputs/gso-T116.txt`, `inputs/gso-cvp.txt` | 実行が読んだ Gram–Schmidt のデータ（16 進の倍精度数、厳密） |
| `inputs/b0.json` | B₀: 形式、S の生成元、類の行列 A₁, A₂、基底変換 |
| `tables/reps.json` | 類の表の 806 個の軌道代表とその最小値 |
| `num/num.json` | 誤差の補題（付録 §A.2）のデータ |
| `recorded/enum/2026-10-22-sl29-enum.c` | 記録した全実行のバイナリのソース。ファイル名がバイナリ（ELF の記号表）に入るので名前を保つ |
| `recorded/enum/2026-10-22-sl29-verify-a.py` | 記録した実行のドライバ（入力の準備、T の分割の統合、C の目標の選択）。実行したディレクトリの非公開のファイルを読む。何が実行されたかの記録として収める |
| `recorded/T116/` | 4 つの分割 j = 0..3 の `T116-<j>of4.ckpt`, `T116-progress-<j>of4.json`, `T116-<j>-job.log` |
| `recorded/merge/` | `merge.json`（符号を除いて 9,293,340 本のベクトル、18,513,600 類、806 軌道、最小値 98）と `merge-job.log` |
| `recorded/N232/N232.log` | N の実行の結果の行 |
| `recorded/cvp/` | 各格子の `L112.<k>.out`（目標ごとに 1 行: キー、半径、命中、節点数、秒）と `L112.<k>.progress.json`。対照の同じもの `control-class0.out`, `control-class0.progress.json`。3 つのジョブ A, B, C の要約 `decide-c*.json` とそのログ `decide-c*-job.log` |
| `recorded/lean-data/` | `export-job.log`, `num-job.log`: 格子のファイルと `num/num.json` を書いたジョブ |
| `recorded/RECORD.json` | 各ファイルの sha256、実行が書いたときのパス、コマンド、開始と終了、CPU 時間、終了状態、再開。バイナリのビルド |
| `enum-v2/` | 記録版の列挙器の修正版 `enum.c`、`CHANGES.md`（何を変え、何を変えていないか）、`check-runs.py`（enum-v2 の実行の記録を検査）、`tests/`（`tests/README.md` で説明） |
| `rerun/` | 記録した実行と同じ機械で、全ジョブ T, N, C を enum-v2 でやり直したもの。`RECORD.json`、`T116/`（`record-<j>.json`, `T116-<j>of4.ckpt`, `T116-progress-<j>of4.json`）、`N232/`（`N232.log`, `record.json`）、`C/` の各格子と対照（`cvp-c-L112.<k>`, `cvp-c-control`）の出力 `cvp-c-*.out`、その識別 `cvp-c-*.out.id`、進捗 `cvp-c-*.json`、記録 `cvp-c-*.record.json`、ログ `cvp-c-*.log`、`checks/`（`check-runs-T-N.out`, `check-runs-C.out`, `compare.out`, `compare-record.json`）、陽性対照 `controls-v2/` と `controls-recorded/`（`out.txt`, `record.json`）、ログ `logs/t116-<j>.log`, `logs/n232.log`, `logs/c.log` |
| `theorem_code_map.md` | 還元の補題の各仮定、それを与える実行、検査、信頼するもの（英語） |
| `assets/enum/enum` | 記録した全実行のバイナリ（sha256 `dc9354d3…`） |
| `assets/runs/T116/T116-<j>of4.bin` | T の出力: 符号を除いたベクトルごとに 64 ビットの記録 `code << 8 | norm`（74.3 MB） |
| `assets/runs/cvp/*.tg` | 各格子と対照の C の目標（15.7 MB） |
| `assets/lattices/L112.XX.lat.json`, `L112.XX.tau.json` | 格子ごとの枠、Gram 行列、貼り合わせ、相手のデータ、目標とその 10 進の文字列。`lean/tools/gen_data.py` がここから Lean のデータを書く（19.3 MB） |

## 確かめ方

```
bash code/verify/fetch.sh                        # Release 資産。assets.SHA256SUMS と照合
python3 -I code/verify/v5_wb2_links.py           # 約 2 分、numpy が必要
python3 -m pytest code/tests/test_v5.py          # つながれた各ファイルを変えると、その検査が失敗すること
```

`v5_wb2_links.py` は列挙をせずに次を確かめます。T の出力から組み直した類の表とその 806 軌道、全類の語（hT1, hT2）。各格子の相手のデータと表の照合（hT3）。バイナリが読んだファイルが Lean のデータの行列と文字列であること、実行の目標が Lean のデータの目標であること、各格子のファイルの Gram 行列が公開したものであること。記録版のバイナリが GSO のファイルを出力すること。全出力の行数と命中。ジョブのログ。記録版のソースのどの中間値もあふれないことを示す整数の上界。検査の一覧はその docstring にあります。

下の再実行の記録は、このディレクトリで次のように確かめます。

```
python3 -I enum-v2/check-runs.py --runs rerun/T116 --bin assets/runs/T116 --T-input inputs/T116.in \
    --T-gso inputs/gso-T116.txt --N-log rerun/logs/n232.log rerun/N232/N232.log --N-input inputs/Mprime.in
python3 -I enum-v2/check-runs.py --runs rerun/C --tg-dir assets/runs/cvp --C-input inputs/Mprime.in --C-gso inputs/gso-cvp.txt
```

enum-v2 と記録版のバイナリの比較試験は `python3 -I enum-v2/tests/compare.py assets/enum/enum <enum-v2 のバイナリ> <作業用ディレクトリ>` です（約 30 分。[enum-v2/tests/README.md](enum-v2/tests/README.md)）。

記録版のバイナリの再ビルド: 記録した実行の CPU（Intel Core Ultra 9 288V）で gcc 15.2.0 により `gcc -O3 -march=native -fno-fast-math -ffp-contract=off -o enum 2026-10-22-sl29-enum.c -lm` とすると、ソースのファイル名を保つ限り `assets/enum/enum` とバイト単位で同じファイルになります。別の CPU やコンパイラではバイナリが変わります。同じ計算をするかどうかは付録 §A.3 の問題で、ハッシュの問題ではありません。

## 記録からわかること

- **T**（4 分割、36.8 CPU 時間）: どの分割も再開なしで終わり、接頭辞の数（654,262）が等しい。チェックポイント、進捗のファイル、ログの最後の行が一致する。
- **N**（半径 232、2.0 CPU 時間）: `hit=-1`。チェックポイントは無く、記録はログの 1 行。
- **C**（12 ファイルに 12,426 個の目標、半径 118–134、対照を含め 11.85 CPU 時間）: 出力のすべての行が `hit = -1` で、各出力の行数は目標のファイルと等しい。進捗のファイルは `"state": "running"` のままです。記録版のバイナリのモード C は最後の状態を書かないためです。完了の根拠は、行数、進捗のファイルの `done`、`decide-c?.json` の `ncvp`、各格子を `ノルム ≤ 8 なし` で締めくくるジョブのログです。ジョブ `decide-cA` の最初の試行は、C の実行の前、6 秒でメモリの上限に達して止まり、使っていません。`recorded/RECORD.json` に記録しています。
- 記録版のバイナリのログは日本語です（`GSO をファイルから読んだ`, `接頭辞`, `節点`, `再開`, `解`, `浮動小数点だけ通ったもの`）。
- 記録したジョブの中の陽性対照: 類 0（496 番目の目標で、半径 120 でノルム 120 の命中）、類 5（表の引き当て 116 + 116）、類 210（表の中に見つかる、b = 116）。
- 出力を出す前に止まったジョブのログは公開していません。
- ここにあるテキストの記録の一部は、実行が書いたファイルと異なります。実行したディレクトリのパスの接頭辞、ジョブのユニット名、旧い格子名を取り除くか公開名に置き換えました。そのようなファイルごとに、実行が書いたときの sha256 を `recorded/RECORD.json` に記しています。データ、出力、ソースは変えていません。

## enum-v2 による再実行

`enum-v2/enum.c` は、付録 §A.3 が弱い点として挙げた箇所（符号の半減、チェックポイント、C の再開、目標の読み込み、範囲の検査、完了の印）を、探索そのものを変えずに修正したものです。変更はすべて [enum-v2/CHANGES.md](enum-v2/CHANGES.md) にあります。記録した実行と同じ機械で、T, N, C の全ジョブをこれでやり直しました（53.8 CPU 時間、`rerun/`）。

- T の 4 つの出力は記録版と sha256 が等しく、節点数も等しい。
- 半径 232 の N は `hit=-1` で、節点数も等しい。
- C のすべての出力のすべての行で、対照も含め、キー、半径、命中、節点数が記録版と等しい。
- `enum-v2/check-runs.py` はこの記録で通り、試験 `enum-v2/tests/compare.py` も通る（`rerun/checks/`）。
- 記録版の実行に無かった陽性対照を、両方のバイナリで実行した（`rerun/controls-v2/`, `rerun/controls-recorded/`）。ノルム 98 の B₀ のベクトル x について M″ = M′ + ℤx にモード N をかけると、半径 232 で命中し（探索は最初の命中で止まり、ここではノルム 182）、半径 98 でも命中し、半径 97 では命中しない。ノルム 116 以下のベクトルを持たず 232 以下のベクトルを持つ 2 つの剰余類 x + M′（case (i) の目標と同じ状況）にモード C をかけると、半径 232 でそれぞれ命中する。

出力が等しいことは、同じ機械の上で 2 つのバイナリを互いに試したものです。列挙が完全であることは示さず、独立な検証でもありません。

## 未決のこと

- 列挙の完全性（半径以内のベクトルをすべて訪問すること）は手書きの証明（付録 §A.3）で、形式化されておらず、人による査読も受けていません。
- Lean の開発は hN, hT1–hT3, hC を仮定とします。ビルドは最後まで通り（[lean/axioms.txt](../../lean/axioms.txt) に各定理の公理を記録）、確かめられるのは還元であって、5 つの事実ではありません。
- この命題について他に走らせたプログラムは、fplll による列挙だけです。類の座標、軌道の計算、最近ベクトルのコードは独自ですが、入力、貼り合わせ、還元を共有します（第 5 章、各列挙が与えるものの節）。同じ表と同じ判定を出しましたが、照合であって第 2 の証明ではありません。そのコードと記録はこのリポジトリにはありません。

## 独立に確かめる人へ

新しい実装が出すべきものと、照合する数:

- **共有される入力。** B₀ とその形式、各格子の貼り合わせ（枠、Φ, Ψ）、類写像、類への S の作用、還元の補題、目標の一覧は、この論証のどの経路にも共通です。公開した Gram 行列から組み立て直す検証は、ここから読み込む検証より独立性が高くなります。
- **T.** G_T(y) ≤ 116 となる B₀ のベクトル y すべて（符号を除いて）: 9,293,340 本、M′ を法として 18,513,600 類、S の作用で 806 軌道、最小値 98。
- **N.** ノルム 232 以下の 0 でない M′ のベクトルは無い。M′ のノルムは 58 の倍数なので、これは M′ の最小値が 290 以上であることを意味します。
- **C.** 各格子の `assets/runs/cvp/L112.XX.tg` の目標（合計 12,426）について、剰余類の中に目標の半径以内のベクトルは無い。
- 比較のための主張そのもの: 各 L112.XX はノルム 8 以下の 0 でないベクトルを持たない。別の経路でこれを確かめるなら、上のどれも必要ありません。
