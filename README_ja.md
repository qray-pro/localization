# UUV外部航法推定器（MATLAB）

測位側をA、推定したい機体をBとする。BのINSが出力する位置・機首方位・標準偏差と、Aが音響測位して送信するBの位置を使う。BのINSをそのまま運転したまま、別プロセスで北位置・東位置・機首方位と各1σを計算する。水平位置の基準点はBのINS、方位は真北0°・時計回り。深度は別途Bの深度計出力を用いる。

## まず実行する

ZIPを展開し、下記ファイルがあるフォルダーをMATLABの「現在のフォルダー」にする。追加Toolboxは使用しない。サンプルは固定の合成データで、実海域のログは含まない。

```matlab
[result, packets, metrics] = demo_uuv_nav();   % 航跡・位置誤差・方位誤差を表示
selftest_uuv_nav                              % 解析解、遅延、欠測等の自動チェック
```

同じCSVを使った独立数値計算では、全600秒の水平位置RMSEがINS単独34.23 m、外部推定9.64 m、機首方位RMSEがそれぞれ4.94°、2.00°になる。サンプルは巡航3 kt、INS出力2 Hz、音響送信試行2秒おき、各回独立に成功確率50%。297回の試行中162回成功した。測位時刻はINSのサンプル時刻の間にあり、受信順序の逆転も含む。Bの機体座標系の対地速度をINS方位で回した航法増分、一定成分を持つAの位置・方位誤差を仮定している。

## 実ログに差し替える

```matlab
cfg = uuvNavConfig();
[result, packets] = runUuvNav('B_INS.csv','A_acoustic.csv',cfg);
writetable(result,'B_navigation.csv');
writetable(packets,'acoustic_diagnostics.csv');
```

CSVパスと同じ列名のMATLAB tableを直接渡せる。音響パケットがない場合は第2引数に `[]` を指定する。例は `examples/ins.csv` と `examples/acoustic.csv`。全時刻を同一時系の秒にそろえ、同じ原点・座標系・測位基準点で位置を表す。

### BのINS

|列名|単位・意味|
|---|---|
|t_s|INS解の有効時刻 [s]、単調増加|
|north_m, east_m|BのINS位置 [m]。緯度・経度の変換は下記参照|
|heading_deg|Bの真北基準機首方位 [deg]|
|sigma_n_m, sigma_e_m|位置の北・東それぞれの1σ [m]|
|sigma_heading_deg|機首方位の1σ [deg]|
|yaw_coupled|任意、既定0。直前のINSサンプルからこの行までの位置増分が、Bの機体座標系の速度をINS方位で回転して作られたと確認できる場合に1|
|reanchor|任意、既定0。信頼できるINS再初期化・基準切替の行で1。この時刻のINS位置・方位・1σに合わせ、過去の音響補正・履歴をクリアする|

水平位置精度が1値の機器では、その値の定義を確認する。各軸共通の1σなら両列に同じ値を入れる。水平2次元RMSが明記され、かつ等方的とみなせる場合は各列にRMS/√2を入れる。CEP、95%半径、角度単位の緯度・経度精度は各軸1σ [m] へ換算する。機器仕様で無効を示す0や欠測フラグは前処理で判別する。

### Aから届いた音響位置

|列名|単位・意味|
|---|---|
|t_meas_s|AがBを測位した有効時刻 [s]|
|t_recv_s|Bがパケットを受信した時刻 [s]|
|b_n_m, b_e_m|Aが計算・送信したBの位置 [m]|
|a_n_m, a_e_m|同じ測位時刻のAの音響装置基準点の位置 [m]|
|depth_diff_m|任意、既定0。両方の音響送受波器の深度差 [m]。スラントレンジ誤差から水平距離誤差への変換に使用|
|r_nn_m2, r_ne_m2, r_ee_m2|任意。1回の測位に固有なランダム誤差のN/E共分散 [m²]。対称正定値の2×2行列を指定。3列を省略、または3値ともNaNの行では測距・測角から計算する|

AがBの緯度・経度まで計算済みの場合、Aの方位・音響装置の取付角（後方向きの180°など）はA側で一度反映する。Aの速度はAの航法位置を測位時刻に合わせる補間に使える。Aが測るBの応答器とBのINS位置にオフセットがある場合は、測位時刻のB姿勢と既知の取付位置で同一基準点へ変換してから入力する。Aの姿勢と取付角が未補正の相対測距・測角が届く構成では、この絶対座標化が前処理になる。

### 緯度・経度で使う場合

下記はtableに緯度・経度 [deg] の列がある場合の例。原点は試験海域内の既知点、または初期のB位置を採用する。

```matlab
origin = [ins.lat_deg(1), ins.lon_deg(1)];
ne = uuvLocalNE('toNE',[ins.lat_deg ins.lon_deg],origin);
ins.north_m = ne(:,1); ins.east_m = ne(:,2);
ne = uuvLocalNE('toNE',[ac.b_lat_deg ac.b_lon_deg],origin);
ac.b_n_m = ne(:,1); ac.b_e_m = ne(:,2);
ne = uuvLocalNE('toNE',[ac.a_lat_deg ac.a_lon_deg],origin);
ac.a_n_m = ne(:,1); ac.a_e_m = ne(:,2);
[result, packets] = runUuvNav(ins,ac);
ll = uuvLocalNE('toLL',[result.north_m result.east_m],origin);
result.lat_deg = ll(:,1); result.lon_deg = ll(:,2);
```

変換にはWGS84楕円体表面を原点の接平面に投影する式とその逆変換を使用する。深度は別に扱う。局所航法用で、長距離での真北と原点の投影北の差を厳密に扱いたい場合は航法座標系を区間ごとに定義する。

## リアルタイムで呼ぶ

起動時に1回だけオブジェクトを生成し、同じオブジェクトを次のINSサンプルでも使用する。各サンプルに対し、前回以降に受信済みのパケットをまとめて渡す。音響の有効時刻を挟むINSサンプルがそろう直後に反映できる。

```matlab
f = UuvNavFilter(uuvNavConfig());
s = struct('t',0,'ne',[100;20],'headingDeg',350, ...
    'posStdM',[8;8],'headingStdDeg',3,'yawCoupled',true);
[y0,~] = f.step(s,[]);

s.t = 1; s.ne = [101.5;19.7];
y1 = f.step(s,[]);                            % 音響欠測中も位置を出力
s.t = 2; s.ne = [103.0;19.4];
z = struct('t',0.6,'ne',[104;26],'aNE',[185;30],'depthDiffM',0);
[y2,info] = f.step(s,z);                       % 時刻0.6の測位が時刻2までに到着
disp([y2.ne; y2.headingDeg]); disp(info);
```

`y.correctionNE`、`y.headingCorrectionDeg` はその時刻のINSに足した補正量。`y.covNEHeading` は順序 [北 m, 東 m, 方位 rad] の3×3共分散。`y.headingStdDeg` とCSVの方位1σは度単位。周波数ごとの計算時間は機上計算機で評価する。

## 推定モデルと設定

Bの推定量は北位置、東位置、INS方位に足す角度 δψ。Aで共通に生じる誤差を扱うため、Aの北・東の位置ずれと音響絶対方位のずれの3成分を追加した6状態EKFを用いる。

- **Bの位置予測**　入力はINSの連続する位置の差 Δp。 `yaw_coupled=1` の区間では p ← p + Rot(δψ) Δp とする。Rotは北・東平面で時計回りを正にする回転。0の区間では p ← p + Δp。方位出力は (INS方位 + δψ) を0～360°へ折り返す。DVL・GNSSはBのINSが内部融合した情報として使え、外部から生の加速度、角速度、DVL速度を渡す必要はない。
- **方位を推定できる条件**　DVLボトムロックが成立し、INSの変位がその機体基準速度とINS方位に支配される潜航中の区間では1を選べる。GNSSによる絶対位置修正・航法解のジャンプ・方位との結び付きが確認できない区間では0とする。0の区間や停止中は変位から新しい方位情報が生じない。過去の航走で生じた位置・方位間の相関は保持される。初めから全区間0の場合、音響は位置を補正し、方位出力はINSと一致する。機器の内部モデルや状態間共分散が得られる場合は、それを用いると方位との結び付きをより忠実に表現できる。
- **INSの標準偏差**　初期共分散を各軸の1σの二乗で設定する。連続するINS位置を独立な観測として何度も融合することは避ける。`useInsSigmaGrowth=true` では、各軸の単位時間当たりの分散増加と設定したランダムウォーク分散率の大きい方を使う。方位はラジアン換算。初期化後にINSのσが下がっただけで外部推定の分散を縮小する処理は行わない。機器内の時刻間共分散が不明なので、分散差はQの近似であり、方位由来の位置誤差と重なる場合もある。ログで確かめたランダムウォークのみを使うには `cfg.useInsSigmaGrowth=false;` とする。機器出力のσと外部推定のσは区別する。
- **音響観測**　Aの報告位置を a、Aの位置誤差（報告値－真値）を b、Aの絶対方位の共通誤差を α とすると、Bの報告音響位置の予測値は a + Rot(α) (p + b − a)。Aの誤差はパケット間で持ち越す。同一誤差を独立な観測雑音として繰り返し平均する影響を抑える。BとAの初期誤差は独立かつ各軸無相関と仮定している。両機共通のGNSS誤差や推定結果の相互フィードバックがある場合、絶対位置の1σには相関モデルが別途必要になる。
- **観測共分散**　既定の20 m・20°は両側一様分布の半幅と仮定し、各1σを半幅/√3とする。見通し横方向の1σは水平距離ρ × 測角1σ [rad]。スラントレンジs、深度差dに対し、半径方向分散は (s/ρ)²σ距離² + (d/ρ)²σ深度差²。この2方向の一次近似をN/Eに回転する。大きな仰角や装置独自の測位処理がある場合は、実機の共分散を直接渡せる。音響の角度に固定偏りが含まれる場合は、ランダム成分を `bearingStdDeg`、共通成分を `aHeadingStdDeg` に配分する。入力RにAの誤差を含めた場合は重複計上に注意する。
- **遅れて届く測位**　INS区間の途中の測位は、区間内で一定の水平速度を仮定して測位時刻まで予測する。その時点で更新し、後続のINSと既に届いた音響パケットを測位時刻順に再処理する。出力ログは、その時点でBが知り得たリアルタイム推定値のまま保存する。受信成功率50%は更新回数に現れ、有効測位のRにさらに50%の係数を掛ける必要はない。

### 実機で合わせる設定

|設定|初期値|合わせる内容|
|---|---:|---|
|historySec|60 s|バッファに含める最大の測位年齢。遅延、時刻同期精度、INS周期を考慮|
|rangeStdM, bearingStdDeg|11.55 m, 11.55°|音響の各回のばらつき。機器仕様が1σならその値を設定|
|insPosWalkM, insHeadingWalkDeg|各軸0.04 m/√s, 0.01°/√s|Bの位置・方位の最小分散増加率を決める。単位は標準偏差/√s|
|aPosStdM, aHeadingStdDeg|各軸5 m, 1°|Aの初期位置・共通方位誤差の1σ。測位側の航法精度等を設定|
|aPosWalkM, aHeadingWalkDeg|各軸0.02 m/√s, 0.002°/√s|A由来の誤差が潜航中に変化する速さ|
|depthDifferenceStdM|0 m|送受波器間の深度差の1σ|
|nisLimit|13.816|2次元の正規化イノベーション二乗（NIS）の上限。正規近似で99.9%相当。`Inf` でゲート無効|

AおよびBのランダムウォーク等の既定値はデモ用。絶対精度はAの航法誤差、時間同期、DVL取付角、航走距離、測角誤差の時間相関に依存する。

### パケット診断

|status|意味|
|---|---|
|accepted / outlier|受信処理時の更新採用 / NIS超過|
|duplicate|同じ測位時刻の再送。この構成ではAからBへ各測位時刻に一つの観測を想定|
|too_old|履歴範囲外、または再初期化より前|
|future / invalid_time|INS現在時刻より未来の測位 / CSV上で時計が不正または測位時刻が受信時刻より後|
|invalid / geometry|無効な位置・共分散等 / 水平視線の方向を決められない|
|after_end|最終INS出力までに受信されなかった|

`packets.status` と `nis` は各メッセージを最初に処理した時点の記録。さらに古い測位が後から届くと、履歴内の観測のゲートも再評価される。欠測はパケット行を作らない。時刻が一致する重複の排除には、再送で元の測位時刻が保持されることを利用する。

## 参考資料

DVL支援INSでの水平ドリフトと方位・取付角誤差の関係。[Hegrenæsほか, Underwater Transponder Positioning and Navigation of Autonomous Underwater Vehicles](https://www.navlab.net/Publications/Underwater_Transponder_Positioning_and_Navigation_of_Autonomous_Underwater_Vehicles.pdf)

遅延観測時に過去の状態へ戻り、時系列順に再計算する処理。[ROS robot_localization, smooth_lagged_data](https://github.com/cra-ros-pkg/robot_localization/blob/rolling-devel/doc/state_estimation_nodes.rst)
