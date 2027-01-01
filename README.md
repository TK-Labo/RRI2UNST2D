# RRI2UNST2D

https://github.com/user-attachments/assets/d922fac3-b09c-4861-9c57-251e41bb8a58

## Introduction
このプロジェクトでは、降雨流出氾濫 (RRI: Rainfall-Runoff-Inundation) モデルと非構造格子二次元不定流モデル (UNST2D: Unstructured grid 2D unsteady flow model) を連携させ、降雨による流出・氾濫現象をより精度高くシミュレーションするためのモデルを開発しています。
In this project, we are developing a model to more accurately simulate runoff and flooding phenomena caused by rainfall by linking the Rainfall-Runoff-Inundation (RRI) model with the Unstructured grid 2D unsteady flow model (UNST2D).

降雨流出氾濫（RRI）モデルと非構造格子二次元不定流（UNST2D）モデルを結合し，連成計算が可能な解析法を提案しています．RRIモデルをベースに任意領域でUNST-2Dの分担範囲を選択し，RRIモデルで計算された流量フラックスをUNST-2Dモデルの外縁に境界条件として与え，UNST-2Dモデルで計算された水深を重複領域上にあるRRIモデルの各メッシュに水位として逐次返すことで，両モデルの計算結果を整合させながら連成計算を進めます．

## Citation
このコードを利用した計算結果の公表・頒布に際しては、以下の論文を引用してください。
Please cite the following paper when publishing or distributing calculation results using this code.

川池健司, 井上和也, 戸田圭一 (2000) 非構造格子の都市氾濫解析への適用, 水工学論文集, 44: 461-466.
Kenji KAWAIKE, Kazuya INOUE, Kei-ichi TODA (2000) Applications of unstructured meshes to inundation flow analysis in urban area, Annual journal of Hydraulic Engineering, JSCE, 44, 461-466.
https://doi.org/10.2208/prohe.44.461

山村孝輝, 西野駿治, 山田真史, 佐山敬洋, 川池健司, 瀧健太郎 (2025) 流域治水計画検討のための降雨流出氾濫 (RRI) モデルと非構造格子二次元不定流 (UNST-2D) モデルの連成解析法の検討，河川技術論文集, 31: 469–474.
Koki YAMAMURA, Shunji NISHINO, Masafumi YAMADA, Takahiro SAYAMA, Kenji KAWAIKE, Kentaro TAKI (2025) Proposal of coupled analysis of Rainfall-Runoff-Inundation (RRI) model and unstructured flood management planning, Advances in river engineering, JSCE, 31, 469-474.

RRIモデルとの連成計算を行う場合は、あわせてRRIモデルのプログラム利用許諾規約にしたがってください。
If you are performing coupled calculations with the RRI model, please also quote the information specified in the license for the RRI model.
https://www.pwri.go.jp/icharm/research/rri/index_j.html

## Contents

プロジェクトは次の主要なディレクトリとファイルで構成されています:

- `src`:Fortranソースコードが格納されたディレクトリ
  - `src/unst_src`: UNST2Dモデル関連ソースコードが格納されたディレクトリ
    - UNST2Dモデル関連のファイル（`UNST*.f90`）
  - Makefile

The project consists of the following main directories and files:

- `src/`: Directory where Fortran source code is stored
  - `src/unst_src`: Directory where UNST2D model related Fortran source code is stored
    - UNST2D model related files（`UNST*.f90`）
  - Makefile


## Compile
RRIとUNST2Dによる連成計算を行うプログラム`RRI_UNST.exe`を生成する手順は以下の通りです。

1. RRI関連コードの内、`RRI-CUI/source/1.4.2.7`を本プロジェクトの`src`ディレクトリ直下にフォルダごとコピーしてください。
2. RRIのソースコードに連成計算に必要なコードを追加してください。コードの追加方法については [Coupled calculation with the RRI model](#Coupled calculation with the RRI model) を参照してください。
3. `src`ディレクトリで以下のコマンドを実行すると、`RRI_UNST.exe`が生成されます。

The procedure for generating the program RRI_UNST.exe that performs coupled calculations using RRI and UNST2D is as follows.

1. Among the RRI related codes, copy `RRI-CUI/source/1.4.2.7` to the `src` directory of this project.
2. Please add the code required for coupled calculation to the RRI source code. For how to add the code, see [Coupled calculation with the RRI model](#Coupled calculation with the RRI model).
3. Execute the following command in the `src` directory to generate `RRI_UNST.exe`.

Makeコマンドが使用可能な場合 / Make command is available
```bash
make
```
Makeコマンドが使用不能な場合(Windowsのみ) / Make command cannot be used(only windows)
```bash
.\make_win
```


## Run
必要な入力ファイルを準備した後、以下のコマンドを実行すると計算が始まります:
After preparing the necessary input files, run the following command to start the calculation:

```bash
./RRI_UNST.exe
```

## Coupled calculation with the RRI model
RRIモデルとの連成計算を行う場合、国立研究開発法人土木研究所よりRRIモデル（ver.1.4.2.7）を入手し、`RRI.f90`を`RRI_UNST.f90`という名前でコピーし、以下の手順に従って`RRI_UNST.f90`にコードを追加してください。以下の手順の (Line. 行数) で記載の行数は、`RRI.f90` (ver.1.4.2.7) の行数を表します。
GNU patch コマンドが利用可能であれば、パッチ ファイル`modify_rri.patch`を用いて自動的に修正を適用できます。下記のコマンドで、`RRI.f90`に修正を適用した`RRI_UNST.f90`を作成します。ビルドには`RRI_UNST.f90`を使います。`RRI.f90`は変更しません。
配布版の`RRI.f90`は改行コードが CRLF で、`modify_rri.patch`は LF です。改行コードが違うと patch はどの hunk も適用しないため、CR を取り除いてからパッチを適用します。

If you want to perform a coupled calculation with the RRI model, obtain the RRI model (ver.1.4.2.7) from the Public Works Research Institute, copy `RRI.f90` to a file named `RRI_UNST.f90`, and add the code to `RRI_UNST.f90` according to the following procedure. The line numbers in (Line.) in the following procedure refer to the line numbers in `RRI.f90` (ver.1.4.2.7). If you have the GNU patch command available, you can apply the modifications automatically using the patch file `modify_rri.patch`. The commands below create `RRI_UNST.f90`, which is `RRI.f90` with the modifications applied. The build uses `RRI_UNST.f90`, and `RRI.f90` is left unchanged.
The distributed `RRI.f90` uses CRLF line endings, while `modify_rri.patch` uses LF. Because patch rejects every hunk when the line endings differ, the CR characters are removed before the patch is applied.

patchコマンドが使用可能な場合 (src ディレクトリで実行) / patch command is available (run in the src directory)
```bash
make rri_unst_main
```

make コマンドを使わない場合 / Without the make command
```bash
tr -d '\r' < 1.4.2.7/RRI.f90 > 1.4.2.7/RRI_UNST.f90
patch 1.4.2.7/RRI_UNST.f90 < modify_rri.patch
```

patchコマンドが使用不能な場合(python環境が必要)
/ patch command cannot be used (Python environment required)
```bash
python apply_patch.py modify_rri.patch 1.4.2.7/RRI.f90 1.4.2.7/RRI_UNST.f90
```


RRIモデルは以下のURLよりダウンロードできます。
The RRI model can be downloaded from the following URL.
https://www.pwri.go.jp/icharm/research/rri/index_j.html



### Additional Code for RRI.f90

#### 1. Load modules after line.8 and modify line.10 of RRI.f90 (ver.1.4.2.7).

```diff
 !
 program RRI
 use globals
+use unst_globals_mod
+use unst_write_procedures
+use unst_wrfile
+use unst_prewrfile
+use unst_read
+use d1riv_globals_mod
+use unst_d1riv_read
+use unst_1d_main
+use d1riv_breach, only : breach_initialize, breach_finalize
+use unst_restart, only : restart_is_loading, restart_verify
+use unst_rri_restart, only : rri_restart_initialize, rri_restart_load, &
+    rri_restart_save_if_due, rri_restart_open_lines, rri_restart_open_timed
+use string_length_mod, only : message_len
 use runge_mod
-use dam_mod, only: dam_switch, dam_vol_temp
+use dam_mod, only: dam_switch, dam_vol_temp, dam_vol
 use tecout_mod
 implicit none

```

#### 2. Add variables after line.68 and read the restart settings after line.72 of RRI.f90 (ver.1.4.2.7).

```diff
 character*256 ofile_ro, outdir1, outdir2
 integer kk, l

+integer uflg
+! 破堤計算の初期化のエラーコードと診断メッセージ
+integer :: breach_ios
+character(len=message_len) :: breach_message
+! リスタート機能と出力ファイルの初期化のエラーコードと診断メッセージ
+integer :: restart_ios
+character(len=message_len) :: restart_message
+! 主ループで最初に計算する時間ステップの番号 (リスタートでは再開時刻の次のステップ)
+integer :: t_start
+uflg = 0
+
 !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
 !!! STEP 0: FILE NAME AND PARAMETER SETTING
 !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
 call RRI_Read
+call rri_restart_initialize(tec_switch, restart_ios, restart_message)  ! リスタートの設定の読み込み/read the restart settings
+if (restart_ios /= 0) then
+    write(*, *) 'UNST2D - ERROR: ', trim(restart_message)
+    error stop 1
+endif

 !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
 !!! STEP 1: FILE READING
```

#### 3. Hydro file opening at line.384-385 of RRI.f90 (ver.1.4.2.7).

Open the files only when not restarting.

```diff
 ! hydro file
 if( hydro_switch .eq. 1 ) then
  open( 5, file = location_file, status = "old")
- open(1012, file = hydro_file )
- open(1013, file = hydro_hr_file )
+ ! リスタート機能で再開する場合は、主ループの直前に再開時刻までに切り詰めて開きます。
+ if (.not. restart_is_loading()) then
+  open(1012, file = hydro_file )
+  open(1013, file = hydro_hr_file )
+ endif
  i = 1
  do
   read(5,*,iostat=ios) ctemp, itemp, itemp
```

#### 4. Water balance file opening at line.493 and line.496-497 of RRI.f90 (ver.1.4.2.7).

Open the file and write the initial values only when not restarting.

```diff
 sout = 0.d0
 si = 0.d0
 sg = 0.d0
-open( 1000, file = outfile_storage )
 call storage_calc(hs, hr, hg, ss, sr, si, sg)
 sinit = ss + sr + si + sg
-write(1000, '(1000e15.7)') rain_sum, pevp_sum, aevp_sum, sout, ss + sr + si + sg, &
-  (rain_sum - aevp_sum - sout - (ss + sr + si + sg) + sinit), ss, sr, si, sg
+! リスタート機能で再開する場合は、主ループの直前に再開時刻までに切り詰めて開きます。
+if (.not. restart_is_loading()) then
+ open( 1000, file = outfile_storage )
+ write(1000, '(1000e15.7)') rain_sum, pevp_sum, aevp_sum, sout, ss + sr + si + sg, &
+   (rain_sum - aevp_sum - sout - (ss + sr + si + sg) + sinit), ss, sr, si, sg
+endif

 ! reading rainfall data
 open( 11, file = rainfile, status = 'old' )
```

#### 5. End of file condition after line.508 of RRI.f90 (ver.1.4.2.7).

This modification is for compilation with gfortran.

```diff
   read(11, *, iostat = ios) (rdummy, j = 1, nx_rain)
  enddo
  if( ios.lt.0 ) exit
+ if( ios.ne.0 ) exit
  tt = tt + 1
 enddo
 tt_max_rain = tt - 1
```

#### 6. Rain setting after line.528 of RRI.f90 (ver.1.4.2.7).

```diff
 ! unit convert from (mm/h) to (m/s)
 qp = qp / 3600.d0 / 1000.d0

+dtrain = t_rain(1) - t_rain(0)
+
 do j = 1, nx
  rain_j(j) = int( (xllcorner + (dble(j) - 0.5d0) * cellsize - xllcorner_rain) / cellsize_rain_x ) + 1
 enddo
```

#### 7. Call UNST2D after line.577 of RRI.f90 (ver.1.4.2.7).

```diff
  close(11)
 endif

+call unst_rdat(ny_rain, qp, nx_rain, tt_max_rain, &
+    ny, nx, lasth, dt, &
+    xllcorner_rain, yllcorner_rain, cellsize_rain_x, cellsize_rain_y, &
+    xllcorner, yllcorner, cellsize, dir)
+if(d1riv==1) call d1rivdat(lasth, dt, mesh, baseo, fd1riv_cntl)
+call restart_verify(restart_ios, restart_message)  ! 読み込むチェックポイントの照合 (出力ファイルを触る前に行う)/verify the checkpoint before touching the output files
+if (restart_ios /= 0) then
+    write(*, *) 'UNST2D - ERROR: ', trim(restart_message)
+    error stop 1
+endif
+if(d1riv==1) then
+    call breach_initialize(fd1riv_cntl, breach_ios, breach_message)  ! 破堤計算の初期化/initialize the levee breach calculation
+    if (breach_ios /= 0) then
+        write(*, *) 'UNST2D - ERROR: ', trim(breach_message)
+        error stop 1
+    endif
+endif
+call open_unst_output_files(restart_ios, restart_message)  ! 出力ファイルを開く/open output files
+if (restart_ios /= 0) then
+    write(*, *) 'UNST2D - ERROR: ', trim(restart_message)
+    error stop 1
+endif
+if(dsmesh==1) call dsmeshdat(lasth)
+if(plantFN==1) call plantFNdat()
+if(plantDa==1) call plantDadat()
+if(paddydam==1) call paddydat()
+if(drainarea==1) call draindat()
+if(morid==1) call moriddat()
+
+call unst_initiald(dir, nx, ny)
+if(d1riv==1) call d1rivinitiald(unstdt, unst_cfl)
+if(d1riv==1) call d1riv_spinup(dt2)
+if(paddydam==1) call paddyinitiald()
+if(drainarea==1) call draininitiald()
+
+! zero-time output (リスタートでは、元の実行で出力済みのため行いません)
+if (.not. restart_is_loading()) then
+    call diskwrite()
+    call dispwrite()
+endif
+
 ! For TSAS Output (Initial Condition)
 call sub_slo_ij2idx( hs, hs_idx )
 call sub_riv_ij2idx( hr, hr_idx )
```

#### 8. Timestep setting after line.595 and restart processing at line.598 of RRI.f90 (ver.1.4.2.7).

```diff
 out_dt = dble(maxt) / dble(outnum)
 out_dt = max(1.d0, out_dt)
 out_next = nint(out_dt)
+timmax = dble(dt) * dble(calldt)
 tt = 0

-do t = 1, maxt
+t_start = 1
+if (restart_is_loading()) then
+ ! リスタート: チェックポイントから UNST と RRI の状態を復元し、保存した時間ステップの
+ ! 次のステップから計算を再開します。
+ ! restore the UNST and RRI states from the checkpoint
+ call rri_restart_load(t_start, tt, out_next, hs, hr, hg, gampt_ff, &
+   rain_sum, sout, sinit, aevp_sum, pevp_sum, dam_vol, restart_ios, restart_message)
+ if (restart_ios /= 0) then
+  write(*, *) 'UNST2D - ERROR: ', trim(restart_message)
+  error stop 1
+ endif
+
+ ! RRI の出力ファイルを、再開時刻までに切り詰めて追記モードで開きます。
+ ! 水収支の出力は、初期値の行と、各時間ステップの行からなります。
+ call rri_restart_open_lines(1000, outfile_storage, t_start, restart_ios, restart_message)
+ if (restart_ios == 0 .and. hydro_switch .eq. 1) then
+  call rri_restart_open_timed(1012, hydro_file, dble(t_start - 1) * dt, restart_ios, restart_message)
+  if (restart_ios == 0) &
+   call rri_restart_open_timed(1013, hydro_hr_file, dble(t_start - 1) * dt, restart_ios, restart_message)
+ endif
+ ! ダムの出力は、出力ごとに 1 行です。まだ出力していなければ、最初の出力で開きます。
+ if (restart_ios == 0 .and. dam_switch .eq. 1 .and. tt .ge. 1) &
+  call rri_restart_open_lines(1001, "./out/dam_out.txt", tt, restart_ios, restart_message)
+ if (restart_ios /= 0) then
+  write(*, *) 'UNST2D - ERROR: ', trim(restart_message)
+  error stop 1
+ endif
+endif
+
+do t = t_start, maxt

  if(mod(t, 1).eq.0) write(*,*) t, "/", maxt

```

#### 9. UNST2D > RRI after line.1195 of RRI.f90 (ver.1.4.2.7).

```diff
   endif
  endif

+ call unst_qin(ny, nx, i4, qr_ave, qs_ave, hr, hs, area, time, uflg)
+ if(mod(time, timmax) == 0 .and. uflg==0) call predispwrite(time)
+ if(mod(time, timmax) == 0 .and. uflg==0) call prediskwrite(time)
+ if(mod(time, timmax) == 0 .and. uflg==1) then
+  call UNST2D(ny, nx, domain, riv, time, hs, hr)
+
+  ! calculate river and slope interaction
+  call funcrs(hr, hs)
+  write(*,*) 'UNST2D >>> RRI h replaced'
+ endif
+
  ! check water balance
  if(mod(t, 1).eq.0) then
   call storage_calc(hs, hr, hg, ss, sr, si, sg)
```

#### 10. Save the checkpoint after line.1204, and file closing and memory release processing after line.1206 of RRI.f90 (ver.1.4.2.7).

```diff
 (rain_sum - aevp_sum - sout - (ss + sr + si + sg) + sinit), ss, sr, si, sg
  endif

+ ! リスタート用のチェックポイントを保存します。RRI と UNST の状態がそろうのは、
+ ! UNST を呼び出す時刻の、反復の終わりだけです。
+ ! save the checkpoint for restart (only at the coupling time)
+ if(mod(time, timmax) == 0) call rri_restart_save_if_due(t, time, tt, out_next, &
+   hs, hr, hg, gampt_ff, rain_sum, sout, sinit, aevp_sum, pevp_sum, dam_vol)
+
 enddo

+call wrhmax()
+
+write(*, 1999) time
+1999 format('      - normal end -  time=', f8.0)
+
+call close_unst_output_files()
+if(d1riv==1) call breach_finalize()  ! 破堤計算の終了処理/finalize the levee breach calculation
+
+deallocate(baseo, dnox, dnoy, smesh, scv, rthl, ux, uy, xmesh, ymesh, rtuv_x, rtuv_y)
+deallocate(limesh, linode, inf, ko, menode, melink, inl, qin, lkyokai_dx, lkyokai_dy)
+deallocate(unsth, ho, hl, hmax, uummax, vvmmax)
+deallocate(um, umo, umm, uu, vn, vno, vnm, vv)
+deallocate(mn, rnof, lambda, rbeta)
+deallocate(uum, vvm, lhan, lhano, qr_sum, rnx, dl)
+if(plantFN==1) deallocate(plantF_array, plantN_array)
+if(plantDa==1) deallocate(dk_val)
+if(paddydam==1) deallocate(paddyid, pqout_idx, pdrain, min_pmeshid, device)
+if(paddydam==1) deallocate(orifice_num, min_dist, psmesh, dr_dist, dhp, phid)
+if(paddydam==1) deallocate(paddy_q, pqh, drain2phidx)
+if(drainarea==1) deallocate(inf_dr, drp, drr, drr_dist, dhj)
+if(dsmesh==1) then
+    if(any(ds_inf==2)) deallocate(ds_wl)
+    if(dsmesh==1) deallocate(ds_dt, ds_inf, ds2me, ds_upme)
+endif
+if(d1riv==1) deallocate(riv_ndan, h_1d, vv_1d, q_1d, a_1d, r_1d, b_1d, rn_1d)
+if(d1riv==1) deallocate(h_1dmax, ntype_1d, kp_1d, dx_1d, depth_1d, rbed_1d, rzmax_1d)
+if(d1riv==1) deallocate(dan_record, n_tbl, h_table, a_table, r_table, b_table, rn_table)
+if(d1riv==1) deallocate(b_idx_1d, b_dt_1d, b_data_1d, up_h_1d, up_q_1d, b_upme_1d, b_dome_1d)
+if(d1riv==1) deallocate(subflow_input, subq_all, tributaryq_1d, pumpq_1d, sluiceq_1d)
+if(d1riv==1) deallocate(breakq_1d, breakq_l_1d, breakq_r_1d)
+if(d1riv==1) deallocate(weirq_1d, weirq_l_1d, weirq_r_1d, weir_dx_1d)
+if(d1riv==1) deallocate(w_alpha_1d, w_angle_1d, bktype_1d, breach_dx_1d)
+if(d1riv==1) deallocate(ncnct_1d2d, cnct_1d2d_idx, crown_1d, inland_1d)
+
 !pause

 end program RRI
```

## License

Licensed under the [MIT](https://github.com/TK-Labo/RRI2UNST2D/blob/main/LICENSE) license.

Copyright (c) 2025 K.Kawaike & TK Labo

## Coded by

Kenji Kawaike & TK Labo

TK Labo Members:

- Koki Yamamura 2021-2025
- Daiki Baba 2022-2026
- Shunji Nishino 2023-
- Kentaro Taki 2017-
