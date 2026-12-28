! A module that saves and restores the coupled RRI-UNST state for the restart feature.

!-------------------------------------------------------------------------------
! RRI と UNST を結合した計算のリスタート機能を担うモジュールです。
!
! UNST の状態の保存と読み込みには unst_restart サブルーチンを用います。
! RRI の状態は、その追加の状態 (extra 引数) を指定することで書き出すことができます。
!
! チェックポイントに加える RRI 側の状態:
!   - RRI の時間ステップの番号 t
!   - 出力の番号 tt
!   - 次に出力するステップ out_next
!   - 斜面と河道の水深と地下水位 (hs、hr、hg)
!   - 累積浸透深 (gampt_ff)
!   - 水収支の累積量 (rain_sum、sout、sinit、aevp_sum、pevp_sum)
!   - ダムの貯水量 (dam_vol)
!   - RRI から UNST へ渡した流入量 (qin、qinu、qinv)
!   - 1D 河道の境界値 (b_data_1d)
!
! 再開時の出力ファイル:
!   追記継続モードだけに対応します。
!   RRI の出力ファイルの多くは、output_dir の指定に従わないためです。
!-------------------------------------------------------------------------------

module unst_rri_restart
    use unst_globals_mod, only : unsttime, qin, qinu, qinv, d1riv
    use d1riv_globals_mod, only : b_data_1d
    use unst_restart, only : restart_initialize, restart_is_loading, restart_load, &
        restart_save_if_due, io_int, io_real, io_real_1d, io_real_2d
    use unst_restart_write, only : restart_write_new_directory
    use unst_file_util, only : read_line, delete_file
    use string_length_mod, only : path_len
    implicit none
    private

    public :: rri_restart_initialize, rri_restart_load, rri_restart_save_if_due
    public :: rri_restart_open_lines, rri_restart_open_timed
    public :: rri_restart_err_unsupported

    ! エラー コードです。
    ! RRI2UNST2D のリスタートで使えない設定が指定されたことを表します。
    integer, parameter :: rri_restart_err_unsupported = 211

    ! UNST の主制御ファイルのパスです。unst_rdat が読み込むファイルと同じです。
    character(len=*), parameter :: cntl_file = 'UNST2D_cntl.dat'
    ! 時刻の比較に用いる許容誤差 (s) です。
    real(8), parameter :: time_tolerance = 1.0d-6
    ! 出力ファイルを切り詰めるときに使う一時ファイルの拡張子です。
    character(len=*), parameter :: temp_suffix = '.restart_tmp'

    ! 以下は、保存と読み込みの間だけ、RRI の状態を移しておく変数です。
    ! RRI の状態の多くは program RRI の局所変数なので、引数で受け取り、これらの変数に
    ! 移します。unst_restart から呼ばれる transfer_rri_state が、これらの変数を書き出し、
    ! 読み込みます。
    ! RRI の時間ステップの番号
    integer :: rri_t = 0
    ! 出力の番号
    integer :: rri_tt = 0
    ! 次に出力する時間ステップの番号
    integer :: rri_out_next = 0
    ! 斜面の水深 (m)
    real(8), allocatable :: rri_hs(:,:)
    ! 河道の水深 (m)
    real(8), allocatable :: rri_hr(:,:)
    ! 地下水位 (m)
    real(8), allocatable :: rri_hg(:,:)
    ! 累積浸透深 (m)
    real(8), allocatable :: rri_gampt_ff(:,:)
    ! 累積降雨量 (m3)
    real(8) :: rri_rain_sum = 0.0d0
    ! 累積流出量 (m3)
    real(8) :: rri_sout = 0.0d0
    ! 初期貯留量 (m3)
    real(8) :: rri_sinit = 0.0d0
    ! 累積の実蒸発散量 (m3)
    real(8) :: rri_aevp_sum = 0.0d0
    ! 累積の可能蒸発散量 (m3)
    real(8) :: rri_pevp_sum = 0.0d0
    ! ダムの貯水量 (m3)。ダムを計算しない場合は確保しません。
    real(8), allocatable :: rri_dam_vol(:)

contains

!-------------------------------------------------------------------------------
! リスタート機能を初期化します。UNST の主制御ファイルの RESTART= ブロックと諸元
! ファイルを読み込みます。出力ファイルを開く前に呼んでください。失敗した場合は
! ios を 0 以外にして返します。
!   tec_switch: Tecplot 形式の出力を行う場合は 1 / 1 if the Tecplot output is enabled
!   ios: ステータス コード (正常終了なら 0) / The status code (0 on success)
!   message: 診断メッセージ / Diagnostics message
!-------------------------------------------------------------------------------
subroutine rri_restart_initialize(tec_switch, ios, message)
    integer, intent(in) :: tec_switch
    integer, intent(out) :: ios
    character(len=*), intent(out) :: message

    call restart_initialize(cntl_file, ios, message)
    if (ios /= 0) return
    if (.not. restart_is_loading()) return

    ! 再開するときに使えない設定を確かめます。
    if (restart_write_new_directory()) then
        ios = rri_restart_err_unsupported
        message = 'output_dir cannot be used in RRI2UNST2D. ' // &
                  'Leave it blank to continue the existing output files.'
        return
    endif
    if (tec_switch == 1) then
        ios = rri_restart_err_unsupported
        message = 'the Tecplot output (tec_switch = 1) cannot be used with the restart.'
        return
    endif

end subroutine rri_restart_initialize

!-------------------------------------------------------------------------------
! チェックポイントを読み込み、UNST と RRI の状態を復元します。RRI と UNST の全ての
! 初期化の後、RRI の主ループの直前に呼んでください。失敗した場合は ios を 0 以外に
! して返します。
!   t_start: 再開後に最初に計算する RRI の時間ステップの番号 / The first time step
!            of RRI after the restart
!   tt: 出力の番号 / The output counter
!   out_next: 次に出力する時間ステップの番号 / The next output step
!   hs, hr, hg: 斜面と河道の水深 (m) と地下水位 (m) / Slope and river depth and
!               groundwater level
!   gampt_ff: 累積浸透深 (m) / The accumulated infiltration depth
!   rain_sum, sout, sinit: 累積降雨量、累積流出量、初期貯留量 (m3) / The accumulated
!                          rainfall, outflow and initial storage
!   aevp_sum, pevp_sum: 累積の実蒸発散量と可能蒸発散量 (m3) / The accumulated actual
!                       and potential evapotranspiration
!   dam_vol: ダムの貯水量 (m3)。ダムを計算しない場合は確保しないまま渡してください /
!            The dam storage. Pass it unallocated if dams are not calculated
!   ios: ステータス コード (正常終了なら 0) / The status code (0 on success)
!   message: 診断メッセージ / Diagnostics message
!-------------------------------------------------------------------------------
subroutine rri_restart_load(t_start, tt, out_next, hs, hr, hg, gampt_ff, &
                            rain_sum, sout, sinit, aevp_sum, pevp_sum, dam_vol, ios, message)
    integer, intent(out) :: t_start
    integer, intent(inout) :: tt, out_next
    real(8), allocatable, intent(inout) :: hs(:,:), hr(:,:), hg(:,:), gampt_ff(:,:)
    real(8), intent(inout) :: rain_sum, sout, sinit, aevp_sum, pevp_sum
    real(8), allocatable, intent(inout) :: dam_vol(:)
    integer, intent(out) :: ios
    character(len=*), intent(out) :: message

    call stash_rri_state(0, tt, out_next, hs, hr, hg, gampt_ff, &
                         rain_sum, sout, sinit, aevp_sum, pevp_sum, dam_vol)
    call restart_load(ios, message, extra=transfer_rri_state)
    call unstash_rri_state(t_start, tt, out_next, hs, hr, hg, gampt_ff, &
                           rain_sum, sout, sinit, aevp_sum, pevp_sum, dam_vol)
    ! 保存した時間ステップの次のステップから再開します。
    if (ios == 0) t_start = t_start + 1

end subroutine rri_restart_load

!-------------------------------------------------------------------------------
! 保存時刻に達していれば、UNST と RRI の状態をチェックポイントに保存します。
! RRI の主ループで UNST を呼び出す時刻 (呼び出し間隔 timmax の倍数の時刻) の、
! 反復の終わりに呼んでください。RRI と UNST の状態がそろうのは、この時点だけです。
! 保存の有無は計算結果に影響しません。
!   t: RRI の時間ステップの番号 / The time step of RRI
!   time: RRI の計算時刻 (s) / The simulation time of RRI
!   その他の引数は rri_restart_load と同じです / The others are the same as
!   rri_restart_load
!-------------------------------------------------------------------------------
subroutine rri_restart_save_if_due(t, time, tt, out_next, hs, hr, hg, gampt_ff, &
                                   rain_sum, sout, sinit, aevp_sum, pevp_sum, dam_vol)
    integer, intent(in) :: t
    real(8), intent(in) :: time
    integer, intent(inout) :: tt, out_next
    real(8), allocatable, intent(inout) :: hs(:,:), hr(:,:), hg(:,:), gampt_ff(:,:)
    real(8), intent(inout) :: rain_sum, sout, sinit, aevp_sum, pevp_sum
    real(8), allocatable, intent(inout) :: dam_vol(:)

    ! 保存した時間ステップの番号 (使いません)
    integer :: t_dummy

    ! チェックポイントの保存時刻を、RRI の計算時刻にそろえます。UNST を呼び出さなかった
    ! 場合は、unsttime が前の呼び出しの時刻のままだからです。
    ! NOTE: unsttime は、次に UNST を呼び出したときに、その区間の始まりの時刻に
    !       設定し直されます。このため、ここで変えても計算結果は変わりません。
    unsttime = time

    call stash_rri_state(t, tt, out_next, hs, hr, hg, gampt_ff, &
                         rain_sum, sout, sinit, aevp_sum, pevp_sum, dam_vol)
    call restart_save_if_due(time, extra=transfer_rri_state)
    call unstash_rri_state(t_dummy, tt, out_next, hs, hr, hg, gampt_ff, &
                           rain_sum, sout, sinit, aevp_sum, pevp_sum, dam_vol)

end subroutine rri_restart_save_if_due

!-------------------------------------------------------------------------------
! RRI の状態を、このモジュールの変数に移します。配列は move_alloc で移すので、
! 複製は作りません。unstash_rri_state で元に戻すまで、引数の配列は確保されていない
! 状態になります。
!   t: RRI の時間ステップの番号 / The time step of RRI
!   その他の引数は rri_restart_load と同じです / The others are the same as
!   rri_restart_load
!-------------------------------------------------------------------------------
subroutine stash_rri_state(t, tt, out_next, hs, hr, hg, gampt_ff, &
                           rain_sum, sout, sinit, aevp_sum, pevp_sum, dam_vol)
    integer, intent(in) :: t, tt, out_next
    real(8), allocatable, intent(inout) :: hs(:,:), hr(:,:), hg(:,:), gampt_ff(:,:)
    real(8), intent(in) :: rain_sum, sout, sinit, aevp_sum, pevp_sum
    real(8), allocatable, intent(inout) :: dam_vol(:)

    rri_t = t
    rri_tt = tt
    rri_out_next = out_next
    call move_alloc(hs, rri_hs)
    call move_alloc(hr, rri_hr)
    call move_alloc(hg, rri_hg)
    call move_alloc(gampt_ff, rri_gampt_ff)
    rri_rain_sum = rain_sum
    rri_sout = sout
    rri_sinit = sinit
    rri_aevp_sum = aevp_sum
    rri_pevp_sum = pevp_sum
    call move_alloc(dam_vol, rri_dam_vol)

end subroutine stash_rri_state

!-------------------------------------------------------------------------------
! stash_rri_state で移した RRI の状態を、引数に戻します。
!   t: RRI の時間ステップの番号 / The time step of RRI
!   その他の引数は rri_restart_load と同じです / The others are the same as
!   rri_restart_load
!-------------------------------------------------------------------------------
subroutine unstash_rri_state(t, tt, out_next, hs, hr, hg, gampt_ff, &
                             rain_sum, sout, sinit, aevp_sum, pevp_sum, dam_vol)
    integer, intent(out) :: t, tt, out_next
    real(8), allocatable, intent(inout) :: hs(:,:), hr(:,:), hg(:,:), gampt_ff(:,:)
    real(8), intent(out) :: rain_sum, sout, sinit, aevp_sum, pevp_sum
    real(8), allocatable, intent(inout) :: dam_vol(:)

    t = rri_t
    tt = rri_tt
    out_next = rri_out_next
    call move_alloc(rri_hs, hs)
    call move_alloc(rri_hr, hr)
    call move_alloc(rri_hg, hg)
    call move_alloc(rri_gampt_ff, gampt_ff)
    rain_sum = rri_rain_sum
    sout = rri_sout
    sinit = rri_sinit
    aevp_sum = rri_aevp_sum
    pevp_sum = rri_pevp_sum
    call move_alloc(rri_dam_vol, dam_vol)

end subroutine unstash_rri_state

!-------------------------------------------------------------------------------
! RRI 側の状態と、RRI から UNST へ渡した値を、書き出す、または読み込みます。
! 書き出しと読み込みで同じ手続きを共有し、項目の並びが食い違わないようにします。
! RRI 側の状態は、stash_rri_state で移したこのモジュールの変数を使います。
!   unit: 装置番号 / The unit
!   mode: io_* 手続きに渡す、書き出しまたは読み込みのフラグ / The flag for writing
!         or reading, passed to the io_* procedures
!-------------------------------------------------------------------------------
subroutine transfer_rri_state(unit, mode)
    integer, intent(in) :: unit
    integer, intent(in) :: mode

    ! 時間ステップと出力の番号です。
    call io_int(unit, 'rri_t', rri_t, mode)
    call io_int(unit, 'rri_tt', rri_tt, mode)
    call io_int(unit, 'rri_out_next', rri_out_next, mode)

    ! 斜面と河道の水深、地下水位、累積浸透深です。
    call io_real_2d(unit, 'rri_hs', rri_hs, mode)
    call io_real_2d(unit, 'rri_hr', rri_hr, mode)
    call io_real_2d(unit, 'rri_hg', rri_hg, mode)
    call io_real_2d(unit, 'rri_gampt_ff', rri_gampt_ff, mode)

    ! 水収支の累積量です。sinit は計算開始時の貯留量で、再開後には求め直せません。
    call io_real(unit, 'rri_rain_sum', rri_rain_sum, mode)
    call io_real(unit, 'rri_sout', rri_sout, mode)
    call io_real(unit, 'rri_sinit', rri_sinit, mode)
    call io_real(unit, 'rri_aevp_sum', rri_aevp_sum, mode)
    call io_real(unit, 'rri_pevp_sum', rri_pevp_sum, mode)

    ! ダムの貯水量です。ダムを計算しない場合は、確保されていない配列として扱います。
    call io_real_1d(unit, 'rri_dam_vol', rri_dam_vol, mode)

    ! RRI から UNST へ渡した流入量と、1D 河道の境界値です。
    ! NOTE: qin、qinu、qinv と b_data_1d は、計算の全期間を通した時刻の添字で RRI が
    !       書き込み、UNST は前の呼び出しの区間で書かれた値も参照します。このため、
    !       保存の対象とします。
    call io_real_2d(unit, 'qin', qin, mode)
    call io_real_2d(unit, 'qinu', qinu, mode)
    call io_real_2d(unit, 'qinv', qinv, mode)
    if (d1riv == 1) call io_real_2d(unit, 'b_data_1d', b_data_1d, mode)

end subroutine transfer_rri_state

!-------------------------------------------------------------------------------
! RRI の出力ファイルを、先頭から指定の行数だけ残して、追記モードで開きます。
! 1 行に 1 つの時間ステップの値を書き出し、時刻の列を持たないファイルに使います。
!   unit: 開く装置番号 / The unit to open
!   path: 出力ファイルのパス / Path of the output file
!   nkeep: 残す行数 / The number of lines to keep
!   ios: ステータス コード (正常終了なら 0) / The status code (0 on success)
!   message: 診断メッセージ / Diagnostics message
!-------------------------------------------------------------------------------
subroutine rri_restart_open_lines(unit, path, nkeep, ios, message)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: path
    integer, intent(in) :: nkeep
    integer, intent(out) :: ios
    character(len=*), intent(out) :: message

    call truncate_file(path, nkeep, huge(1.0d0), ios, message)
    if (ios /= 0) return
    call open_append(unit, path, ios, message)

end subroutine rri_restart_open_lines

!-------------------------------------------------------------------------------
! RRI の出力ファイルを、先頭の列の時刻が指定の時刻以下の行だけ残して、追記モードで
! 開きます。各行の先頭の列に時刻 (s) を書き出すファイルに使います。
!   unit: 開く装置番号 / The unit to open
!   path: 出力ファイルのパス / Path of the output file
!   t_limit: 残す時刻の上限 (s) / The upper limit of the time to keep
!   ios: ステータス コード (正常終了なら 0) / The status code (0 on success)
!   message: 診断メッセージ / Diagnostics message
!-------------------------------------------------------------------------------
subroutine rri_restart_open_timed(unit, path, t_limit, ios, message)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: path
    real(8), intent(in) :: t_limit
    integer, intent(out) :: ios
    character(len=*), intent(out) :: message

    call truncate_file(path, huge(1), t_limit, ios, message)
    if (ios /= 0) return
    call open_append(unit, path, ios, message)

end subroutine rri_restart_open_timed

!-------------------------------------------------------------------------------
! 出力ファイルを、先頭から nkeep 行まで、かつ先頭の列の時刻が t_limit 以下の行の
! 手前までに切り詰めます。一時ファイルへ複製してから、元のファイルへ書き戻します。
!   path: 出力ファイルのパス / Path of the output file
!   nkeep: 残す行数の上限 / The maximum number of lines to keep
!   t_limit: 残す時刻の上限 (s) / The upper limit of the time to keep
!   ios: ステータス コード (正常終了なら 0) / The status code (0 on success)
!   message: 診断メッセージ / Diagnostics message
!-------------------------------------------------------------------------------
subroutine truncate_file(path, nkeep, t_limit, ios, message)
    character(len=*), intent(in) :: path
    integer, intent(in) :: nkeep
    real(8), intent(in) :: t_limit
    integer, intent(out) :: ios
    character(len=*), intent(out) :: message

    ! 一時ファイルのパス
    character(len=path_len) :: temp_path

    temp_path = trim(path) // temp_suffix
    call copy_lines(path, temp_path, nkeep, t_limit, ios, message)
    if (ios /= 0) return
    call copy_lines(temp_path, path, huge(1), huge(1.0d0), ios, message)
    if (ios /= 0) return
    call delete_file(temp_path)

end subroutine truncate_file

!-------------------------------------------------------------------------------
! ファイルの先頭から最大 nkeep 行を複製します。ただし、先頭列の時刻が t_limit を
! 超える最初の行以降は複製しません。先頭列を実数として解釈できない行は、時刻による
! 打ち切り判定の対象外とします。
!   src: 複製元ファイルのパス / The source path
!   dst: 複製先ファイルのパス / The destination path
!   nkeep: 複製する行数の上限 / The maximum number of lines to copy
!   t_limit: 複製する時刻の上限 (s) / The upper limit of the time to copy
!   ios: ステータス コード (正常終了なら 0) / The status code (0 on success)
!   message: 診断メッセージ / Diagnostics message
!-------------------------------------------------------------------------------
subroutine copy_lines(src, dst, nkeep, t_limit, ios, message)
    character(len=*), intent(in) :: src, dst
    integer, intent(in) :: nkeep
    real(8), intent(in) :: t_limit
    integer, intent(out) :: ios
    character(len=*), intent(out) :: message

    ! 複製元と複製先の装置番号
    integer :: unit_src, unit_dst
    ! 読み込んだ 1 行
    character(len=:), allocatable :: line
    ! 複製した行数
    integer :: n
    ! 行の先頭の列の時刻 (s)
    real(8) :: t
    ! 読み込みの iostat
    integer :: ios_read

    ios = 0
    message = ''

    open(newunit=unit_src, file=src, status='old', action='read', iostat=ios, iomsg=message)
    if (ios /= 0) then
        message = '元の出力ファイル "' // trim(src) // '" を開けません: ' // trim(message)
        return
    endif
    open(newunit=unit_dst, file=dst, status='replace', action='write', iostat=ios, &
         iomsg=message)
    if (ios /= 0) then
        message = '出力ファイル "' // trim(dst) // '" を作れません: ' // trim(message)
        close(unit_src)
        return
    endif

    ! 1 行ずつ読み込んで、上限に達するまで複製先に書き出します。
    n = 0
    do while (n < nkeep)
        call read_line(unit_src, line, ios_read)
        if (ios_read /= 0) exit
        read(line, *, iostat=ios_read) t
        if (ios_read == 0) then
            if (t > t_limit + time_tolerance) exit
        endif
        write(unit_dst, '(a)') line
        n = n + 1
    enddo

    close(unit_src)
    close(unit_dst)

end subroutine copy_lines

!-------------------------------------------------------------------------------
! 既存のファイルを、指定の装置番号で追記モードで開きます。
!   unit: 開く装置番号 / The unit to open
!   path: ファイルのパス / Path of the file
!   ios: ステータス コード (正常終了なら 0) / The status code (0 on success)
!   message: 診断メッセージ / Diagnostics message
!-------------------------------------------------------------------------------
subroutine open_append(unit, path, ios, message)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: path
    integer, intent(out) :: ios
    character(len=*), intent(out) :: message

    message = ''
    open(unit=unit, file=path, status='old', position='append', action='write', &
         iostat=ios, iomsg=message)
    if (ios /= 0) then
        message = 'failed to open the output file for restart "' // trim(path) // &
                  '": ' // trim(message)
    endif

end subroutine open_append

end module unst_rri_restart
