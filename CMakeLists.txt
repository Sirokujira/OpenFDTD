cmake_minimum_required(VERSION 3.18.3)

# CUDA は WITH_CUDA=ON のときだけ enable_language() で有効化する
# (nvcc の無い環境・CI でも CPU 版 ofd/ofd_post をビルドできるようにする)
project(openFDTD
  DESCRIPTION "A free and open source FDTD solver"
  LANGUAGES C CXX)

# cmake/Modules ディレクトリをモジュールの検索パスに追加
set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} "${CMAKE_SOURCE_DIR}/cmake/Modules/")

#complex.h での対応に差し替える。
#set(CMAKE_C_STANDARD 99)
set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# ── Windows (MSVC) 対応 ──────────────────────────────────────────────
# libm は存在しない (MATH_LIB を空にする)。ソースは UTF-8 (日本語コメント)。
# M_PI 等は _USE_MATH_DEFINES が必要。
if(MSVC)
    # /utf-8 (と /bigobj) は C/C++ にだけ直接渡す。nvcc は cl.exe 用の / オプションを
    # 理解しないので、CUDA ソースには -Xcompiler で中継する (WITH_CUDA=ON のとき)。
    add_compile_options("$<$<COMPILE_LANGUAGE:C,CXX>:/utf-8>")
    add_compile_options("$<$<COMPILE_LANGUAGE:CUDA>:-Xcompiler=/utf-8>")
    add_compile_definitions(_USE_MATH_DEFINES _CRT_SECURE_NO_WARNINGS NOMINMAX)
    set(MATH_LIB "")
else()
    set(MATH_LIB m)
endif()

find_package(Threads REQUIRED)

# CUDA を使用するかどうかを設定するオプションを追加
option(WITH_CUDA "Enable CUDA support" ON)
if(WITH_CUDA)
    # CMAKE_CUDA_ARCHITECTURES を利用者が -D で与えたか (または環境変数 CUDAARCHS) を
    # 初回 configure で記憶する。enable_language(CUDA) の後は CMake 自身が既定値を
    # キャッシュに書くため、後からでは利用者指定と区別できない。
    if(NOT DEFINED OFD_CUDA_ARCH_USER_SPECIFIED)
        if(DEFINED CMAKE_CUDA_ARCHITECTURES OR DEFINED ENV{CUDAARCHS})
            set(OFD_CUDA_ARCH_USER_SPECIFIED ON CACHE INTERNAL "CMAKE_CUDA_ARCHITECTURES was given by the user")
        else()
            set(OFD_CUDA_ARCH_USER_SPECIFIED OFF CACHE INTERNAL "CMAKE_CUDA_ARCHITECTURES was given by the user")
        endif()
    endif()
    enable_language(CUDA)
    #set(CMAKE_CUDA_HOST_COMPILER /usr/bin/g++)
    message(STATUS ${CMAKE_CUDA_COMPILER})
    message(STATUS ${CMAKE_CUDA_HOST_COMPILER})
    # CUDA を探す（CMake 3.18 より前）
    #find_package(CUDA REQUIRED)
    # CUDAToolkit を探す
    find_package(CUDAToolkit REQUIRED)
    # 既定の GPU アーキテクチャ。-DCMAKE_CUDA_ARCHITECTURES=86 のように与えれば
    # そちらが優先される (例: RTX 30xx = 86, RTX 40xx = 89)。
    # CUDA 13 は sm_60 / sm_70 (Pascal / Volta) のサポートを打ち切ったため、
    # 従来の既定 60 のままだと nvcc 13 で "Unsupported gpu architecture" になる。
    # nvcc のメジャー版で既定を切り替える (13 以降は 75 = Turing 以降)。
    if(NOT OFD_CUDA_ARCH_USER_SPECIFIED)
        if(CMAKE_CUDA_COMPILER_VERSION VERSION_GREATER_EQUAL 13.0)
            set(CMAKE_CUDA_ARCHITECTURES 75)
        else()
            set(CMAKE_CUDA_ARCHITECTURES 60)
        endif()
    endif()
    message(STATUS "CUDA architectures: ${CMAKE_CUDA_ARCHITECTURES} (nvcc ${CMAKE_CUDA_COMPILER_VERSION})")
    #message(STATUS "_MPI マクロが定義されました")
    # CUDA のコンパイラフラグを設定
    #set(CUDA_NVCC_FLAGS "${CUDA_NVCC_FLAGS} -Xcompiler -pthread")
else()
    #message(STATUS "CUDA マクロは定義されていません")
endif()


# MPI を使用するかどうかを設定するオプションを追加
option(WITH_MPI "Enable MPI support" OFF)
# オプションに基づいて _MPI を定義
if(WITH_MPI)
    #before : -D_MPI
    find_package(MPI REQUIRED C)
    #+cuda
    #find_package(MPI REQUIRED)
    add_compile_definitions(_MPI)
    message(STATUS "_MPI マクロが定義されました")
else()
    message(STATUS "_MPI マクロは定義されていません")
endif()

#対応 geometry数
#add_compile_definitions(_ID64)
add_compile_definitions(_ID32)
#add_compile_definitions(_ID16)

#set(CMAKE_SOURCE_DIR ..)
#include_directories(${CMAKE_SOURCE_DIR}/include)
#output folder
set(CMAKE_BINARY_DIR ${CMAKE_SOURCE_DIR}/bin)
set(EXECUTABLE_OUTPUT_PATH ${CMAKE_BINARY_DIR})

#find_package(glfw3 REQUIRED)
#find_package(OpenGL REQUIRED)

# Find CUDA package
# use CUDA?
# Find OpenMP package
find_package(OpenMP REQUIRED)
# Find MPI package

if(WITH_MPI)
    file(GLOB MPI_SOURCES "mpi/*.c")
else()
    file(GLOB SOURCES "sol/*.c")
endif()

# HDF5パッケージの検索

#conda
#set(HDF5_ROOT "$ENV{CONDA_PREFIX}")
find_package(HDF5 REQUIRED COMPONENTS C)
#find_package(HDF5 COMPONENTS)
#find_package(HDF5 COMPONENTS C)
#find_package(hdf5 REQUIRED CONFIG PATHS )
if (HDF5_FOUND)
    message(STATUS "HDF5 が見つかりました。HDF5 サポートを有効にします。")
    # インクルードディレクトリの追加
    #target_include_directories(TimeSeriesHDF5 PRIVATE ${HDF5_INCLUDE_DIRS})

    # ライブラリのリンク
    #target_link_libraries(TimeSeriesHDF5 PRIVATE ${HDF5_LIBRARIES})
    #https://forum.hdfgroup.org/t/cmake-parallel-hdf5-config-scripts-references-hdf-hdf-shared/4605/3
    #set(OP2_HDF5_DEFINITIONS ${HDF5_DEFINITIONS})
    #set(OP2_HDF5_INCLUDE_DIRS ${HDF5_INCLUDE_DIRS})
    #set(OP2_HDF5_LIBRARIES ${HDF5_LIBRARIES})
    # If HDF5 is build with parallel support it requires MPI, which needs
    # to be enabled
    if (HDF5_IS_PARALLEL)
      if (WITH_MPI)
      #  set(OP2_HDF5_INCLUDE_DIRS ${OP2_HDF5_INCLUDE_DIRS} ${MPI_INCLUDE_PATH})
      #  set(OP2_HDF5_LIBRARIES ${OP2_HDF5_LIBRARIES} ${MPI_LIBRARIES})
      #  # MPI is always built with HDF5 if available
      #  set(OP2_MPI_INCLUDE_DIRS ${HDF5_INCLUDE_DIRS} ${OP2_MPI_INCLUDE_DIRS})
      #  set(OP2_MPI_LIBRARIES ${HDF5_LIBRARIES} ${OP2_MPI_LIBRARIES})
      else()
        message(STATUS "HDF5 is built with parallel support requiring MPI, but MPI is disabled")
        message(STATUS "Disabling HDF5 support")
        #set(OP2_WITH_HDF5 OFF)
      endif()
    else()
      message(STATUS "HDF5 is not built with parallel support.")
    endif()
endif()

# CUDA が見つかった場合のみターゲットをビルド
if (WITH_CUDA)
    #if (CUDA_FOUND)
    if (CUDAToolkit_FOUND)
        #CC : nvcc
        message(STATUS "CUDA が見つかりました。CUDA サポートを有効にします。")
        #message(STATUS ${OBJECT_FILES})
        #TODO: Makefile の記述を元に必要なオブジェクトファイルのみに絞る?

        # オブジェクトファイルを生成するカスタムコマンド
        #add_custom_command(
        #    OUTPUT ${OUTPUT_OBJECT}
        #    COMMAND ${CMAKE_C_COMPILER} -c ${SOURCE_FILE} -o ${OUTPUT_OBJECT} -Wall -O2
        #    DEPENDS ${SOURCE_FILE}
        #    COMMENT "Compiling ${SOURCE_FILE} to ${OUTPUT_OBJECT}"
        #    VERBATIM
        #)

        set(SOURCES2
            ${CMAKE_SOURCE_DIR}/sol/input_data.c
            ${CMAKE_SOURCE_DIR}/sol/input2.c
            ${CMAKE_SOURCE_DIR}/sol/outputHdf5.c
            ${CMAKE_SOURCE_DIR}/sol/monitor.c
            ${CMAKE_SOURCE_DIR}/sol/memallocfree1.c
            ${CMAKE_SOURCE_DIR}/sol/memallocfree3.c
            ${CMAKE_SOURCE_DIR}/sol/setup.c
            ${CMAKE_SOURCE_DIR}/sol/setupSize.c
            ${CMAKE_SOURCE_DIR}/sol/setupDispersion.c
            ${CMAKE_SOURCE_DIR}/sol/setupDft.c
            ${CMAKE_SOURCE_DIR}/sol/setupMurHx.c
            ${CMAKE_SOURCE_DIR}/sol/setupMurHy.c
            ${CMAKE_SOURCE_DIR}/sol/setupMurHz.c
            ${CMAKE_SOURCE_DIR}/sol/setupPmlEx.c
            ${CMAKE_SOURCE_DIR}/sol/setupPmlEy.c
            ${CMAKE_SOURCE_DIR}/sol/setupPmlEz.c
            ${CMAKE_SOURCE_DIR}/sol/setupPmlHx.c
            ${CMAKE_SOURCE_DIR}/sol/setupPmlHy.c
            ${CMAKE_SOURCE_DIR}/sol/setupPmlHz.c
            ${CMAKE_SOURCE_DIR}/sol/setupPml.c
            ${CMAKE_SOURCE_DIR}/sol/vfeed.c
            ${CMAKE_SOURCE_DIR}/sol/nearfield_c.c
            ${CMAKE_SOURCE_DIR}/sol/outputChars.c
            ${CMAKE_SOURCE_DIR}/sol/outputZin.c
            ${CMAKE_SOURCE_DIR}/sol/outputSpara.c
            ${CMAKE_SOURCE_DIR}/sol/outputCoupling.c
            ${CMAKE_SOURCE_DIR}/sol/outputCross.c
            ${CMAKE_SOURCE_DIR}/sol/setup_vector.c
            ${CMAKE_SOURCE_DIR}/sol/setupId.c
            ${CMAKE_SOURCE_DIR}/sol/ingeometry.c
            ${CMAKE_SOURCE_DIR}/sol/geomlines.c
            ${CMAKE_SOURCE_DIR}/sol/farfield.c
            ${CMAKE_SOURCE_DIR}/sol/writeout.c
            ${CMAKE_SOURCE_DIR}/sol/utils.c
            ${CMAKE_SOURCE_DIR}/sol/cputime.c
            ${CMAKE_SOURCE_DIR}/sol/plot3dGeom.c
            ${CMAKE_SOURCE_DIR}/sol/ev3d.c
        )

        # CUDA の設定を指定
        set(CUDA_NVCC_FLAGS "${CUDA_NVCC_FLAGS} -gencode arch=compute_60,code=sm_60")

        # Add CUDA executable
        if (WITH_MPI)
            # Add CUDA source files(reject solve.cu)
            #file(GLOB CUDA_SOURCES "cuda/*.cu")
            set(CUDA_SOURCES2
                ${CMAKE_SOURCE_DIR}/cuda/average.cu
                ${CMAKE_SOURCE_DIR}/cuda/check_gpu.cu
                ${CMAKE_SOURCE_DIR}/cuda/cuda_memory.cu
                ${CMAKE_SOURCE_DIR}/cuda/dftNear3d.cu
                ${CMAKE_SOURCE_DIR}/cuda/dispersionEx.cu
                ${CMAKE_SOURCE_DIR}/cuda/dispersionEy.cu
                ${CMAKE_SOURCE_DIR}/cuda/dispersionEz.cu
                ${CMAKE_SOURCE_DIR}/cuda/efeed.cu
                ${CMAKE_SOURCE_DIR}/cuda/eload.cu
                ${CMAKE_SOURCE_DIR}/cuda/info_gpu.cu
                ${CMAKE_SOURCE_DIR}/cuda/initfield.cu
                ${CMAKE_SOURCE_DIR}/cuda/memallocfree2_gpu.cu
                ${CMAKE_SOURCE_DIR}/cuda/memallocfree3_gpu.cu
                ${CMAKE_SOURCE_DIR}/cuda/murH.cu
                ${CMAKE_SOURCE_DIR}/cuda/pbcx.cu
                ${CMAKE_SOURCE_DIR}/cuda/pbcy.cu
                ${CMAKE_SOURCE_DIR}/cuda/pbcz.cu
                ${CMAKE_SOURCE_DIR}/cuda/pmlEx.cu
                ${CMAKE_SOURCE_DIR}/cuda/pmlEy.cu
                ${CMAKE_SOURCE_DIR}/cuda/pmlEz.cu
                ${CMAKE_SOURCE_DIR}/cuda/pmlHx.cu
                ${CMAKE_SOURCE_DIR}/cuda/pmlHy.cu
                ${CMAKE_SOURCE_DIR}/cuda/pmlHz.cu
                ${CMAKE_SOURCE_DIR}/cuda/setup_gpu.cu
                ${CMAKE_SOURCE_DIR}/cuda/updateEx.cu
                ${CMAKE_SOURCE_DIR}/cuda/updateEy.cu
                ${CMAKE_SOURCE_DIR}/cuda/updateEz.cu
                ${CMAKE_SOURCE_DIR}/cuda/updateHx.cu
                ${CMAKE_SOURCE_DIR}/cuda/updateHy.cu
                ${CMAKE_SOURCE_DIR}/cuda/updateHz.cu
                # TPA (二光子吸収)。sol/updateTpa.c と対になる GPU 実装なので
                # SOURCES2 に sol/updateTpa.c を入れないこと (二重定義になる)。
                ${CMAKE_SOURCE_DIR}/cuda/updateTpa.cu
                ${CMAKE_SOURCE_DIR}/cuda/vpoint.cu
            )

            set(MPI_SOURCES2
                ${CMAKE_SOURCE_DIR}/mpi/comm.c
                ${CMAKE_SOURCE_DIR}/mpi/setup_mpi.c
            )
            # 注: E ハロー交換は cuda_mpi/comm_cuda_E.cu (GPU 対応版) を使う。
            #     CPU+MPI 版の mpi/comm_E.c はここには入れない。
            #     cuda_mpi/*.cu は下の file(GLOB CUDA_MPI_SOURCES) で自動的に入る。

            file(GLOB CUDA_MPI_SOURCES "cuda_mpi/*.cu")
            add_library(ofd_cuda_libmpi ${SOURCES2} ${MPI_SOURCES2} ${CUDA_MPI_SOURCES} ${CUDA_SOURCES2})
            target_include_directories(ofd_cuda_libmpi PUBLIC "${PROJECT_SOURCE_DIR}/include")
            target_link_libraries(ofd_cuda_libmpi PRIVATE ${CUDA_LIBRARIES})
            #target_link_libraries(ofd_cuda_libmpi PRIVATE OpenMP::OpenMP_C pthread m)
            target_link_libraries(ofd_cuda_libmpi PRIVATE OpenMP::OpenMP_C Threads::Threads ${MATH_LIB})
            target_link_libraries(ofd_cuda_libmpi PRIVATE MPI::MPI_C HDF5::HDF5)

            #add_executable(ofd_cuda_mpi ${SOURCES2} ${MPI_SOURCES2} ${CUDA_MPI_SOURCES} ${CUDA_SOURCES2} src/cuda_mpi_Main.cu)
            add_executable(ofd_cuda_mpi src/cuda_mpi_Main.cu)
            if(MSVC)
                # MSVC の既定スタック 1MB では FDTD ループが不足する (CPU 版と同じ 16MB)
                target_link_options(ofd_cuda_mpi PRIVATE /STACK:16777216)
            endif()

            #
            target_include_directories(ofd_cuda_mpi PUBLIC "${PROJECT_SOURCE_DIR}/include")

            # Link CUDA libraries
            #ofd_cuda_libmpi
            target_link_libraries(ofd_cuda_mpi PRIVATE ofd_cuda_libmpi)
            target_link_libraries(ofd_cuda_mpi PRIVATE ${CUDA_LIBRARIES})
            #target_link_libraries(ofd_cuda_mpi PRIVATE OpenMP::OpenMP_C pthread m)
            target_link_libraries(ofd_cuda_mpi PRIVATE OpenMP::OpenMP_C Threads::Threads ${MATH_LIB})
            target_link_libraries(ofd_cuda_mpi PRIVATE MPI::MPI_C HDF5::HDF5)
        else ()
            # Add CUDA source files
            file(GLOB CUDA_SOURCES "cuda/*.cu")
            set(CUDA_SOURCES
                ${CMAKE_SOURCE_DIR}/cuda/average.cu
                ${CMAKE_SOURCE_DIR}/cuda/check_gpu.cu
                ${CMAKE_SOURCE_DIR}/cuda/cuda_memory.cu
                ${CMAKE_SOURCE_DIR}/cuda/dftNear3d.cu
                ${CMAKE_SOURCE_DIR}/cuda/dispersionEx.cu
                ${CMAKE_SOURCE_DIR}/cuda/dispersionEy.cu
                ${CMAKE_SOURCE_DIR}/cuda/dispersionEz.cu
                ${CMAKE_SOURCE_DIR}/cuda/efeed.cu
                ${CMAKE_SOURCE_DIR}/cuda/eload.cu
                ${CMAKE_SOURCE_DIR}/cuda/info_gpu.cu
                ${CMAKE_SOURCE_DIR}/cuda/initfield.cu
                ${CMAKE_SOURCE_DIR}/cuda/memallocfree2_gpu.cu
                ${CMAKE_SOURCE_DIR}/cuda/memallocfree3_gpu.cu
                ${CMAKE_SOURCE_DIR}/cuda/murH.cu
                ${CMAKE_SOURCE_DIR}/cuda/pbcx.cu
                ${CMAKE_SOURCE_DIR}/cuda/pbcy.cu
                ${CMAKE_SOURCE_DIR}/cuda/pbcz.cu
                ${CMAKE_SOURCE_DIR}/cuda/pmlEx.cu
                ${CMAKE_SOURCE_DIR}/cuda/pmlEy.cu
                ${CMAKE_SOURCE_DIR}/cuda/pmlEz.cu
                ${CMAKE_SOURCE_DIR}/cuda/pmlHx.cu
                ${CMAKE_SOURCE_DIR}/cuda/pmlHy.cu
                ${CMAKE_SOURCE_DIR}/cuda/pmlHz.cu
                ${CMAKE_SOURCE_DIR}/cuda/setup_gpu.cu
                ${CMAKE_SOURCE_DIR}/cuda/solve.cu
                ${CMAKE_SOURCE_DIR}/cuda/updateEx.cu
                ${CMAKE_SOURCE_DIR}/cuda/updateEy.cu
                ${CMAKE_SOURCE_DIR}/cuda/updateEz.cu
                ${CMAKE_SOURCE_DIR}/cuda/updateHx.cu
                ${CMAKE_SOURCE_DIR}/cuda/updateHy.cu
                ${CMAKE_SOURCE_DIR}/cuda/updateHz.cu
                ${CMAKE_SOURCE_DIR}/cuda/updateTpa.cu
                ${CMAKE_SOURCE_DIR}/cuda/vpoint.cu
            )
            #reduction_sum.cu

            #add_executable(ofd_cuda ${CUDA_SOURCES} src/cuda_Main.cu)
            #add_executable(ofd_cuda ${CUDA_SOURCES} ${OBJECT_FILES} src/cuda_Main.cu)
            add_executable(ofd_cuda ${SOURCES2} ${CUDA_SOURCES} src/cuda_Main.cu)
            if(MSVC)
                # MSVC の既定スタック 1MB では FDTD ループが不足する (CPU 版と同じ 16MB)
                target_link_options(ofd_cuda PRIVATE /STACK:16777216)
            endif()
            #add_executable(ofd_cuda ${SOURCES2} ${CUDA_SOURCES} ${OBJECT_FILES} src/cuda_Main.cu)

            target_include_directories(ofd_cuda PUBLIC "${PROJECT_SOURCE_DIR}/include")

            # Link CUDA libraries
            target_link_libraries(ofd_cuda PRIVATE ${CUDA_LIBRARIES})

            # オプションとして C++ 実行ファイルも追加（CUDA 無効時のデフォルト動作用）
            #set(DEFAULT_TARGET ofd_cuda)

            # Optional: Specify CUDA architectures
            #set(CUDA_ARCHITECTURES "60;70;75;80")
            #add_compile_options(--expt-relaxed-constexpr)

            # Link OpenMP libraries to the target
            if(OpenMP_C_FOUND)
                message(STATUS "OpenMP FOUND.")
                #target_link_libraries(ofd_cuda PRIVATE OpenMP::OpenMP_C)
                target_link_libraries(ofd_cuda PRIVATE OpenMP::OpenMP_C Threads::Threads HDF5::HDF5 ${MATH_LIB})
            else()
                message(STATUS "OpenMP not FOUND.")
                #target_link_libraries(ofd_cuda PUBLIC m)
                target_link_libraries(ofd_cuda PRIVATE Threads::Threads HDF5::HDF5 ${MATH_LIB})
            endif()

        endif()

        # CUDA のプロパティ設定 (オプション)(x)
        #set_target_properties(ofd_cuda PROPERTIES
        #    CUDA_SEPARABLE_COMPILATION ON          # 分離コンパイルを有効にする(x?)
        #    #CUDA_ARCHITECTURES "60;70"            # 対応する CUDA アーキテクチャを指定
        #    CUDA_ARCHITECTURES "60"                # 対応する CUDA アーキテクチャを指定
        #    CUDA_STANDARD 14                       # CUDA の標準 (C++14) を指定
        #)
    else()
        message(WARNING "CUDA が見つかりませんでした。CUDA サポートは無効です。")
    endif()
else()
    if(WITH_MPI)
        #solve.c reject
        set(SOURCES3
            ${CMAKE_SOURCE_DIR}/sol/average.c
            ${CMAKE_SOURCE_DIR}/sol/cputime.c
            ${CMAKE_SOURCE_DIR}/sol/outputHdf5.c
            ${CMAKE_SOURCE_DIR}/sol/dftNear3d.c
            ${CMAKE_SOURCE_DIR}/sol/dispersionEx.c
            ${CMAKE_SOURCE_DIR}/sol/dispersionEy.c
            ${CMAKE_SOURCE_DIR}/sol/dispersionEz.c
            ${CMAKE_SOURCE_DIR}/sol/efeed.c
            ${CMAKE_SOURCE_DIR}/sol/eload.c
            ${CMAKE_SOURCE_DIR}/sol/ev3d.c
            ${CMAKE_SOURCE_DIR}/sol/farfield.c
            ${CMAKE_SOURCE_DIR}/sol/geomlines.c
            ${CMAKE_SOURCE_DIR}/sol/ingeometry.c
            ${CMAKE_SOURCE_DIR}/sol/initfield.c
            ${CMAKE_SOURCE_DIR}/sol/input_data.c
            ${CMAKE_SOURCE_DIR}/sol/input2.c
            ${CMAKE_SOURCE_DIR}/sol/memallocfree1.c
            ${CMAKE_SOURCE_DIR}/sol/memallocfree2.c
            ${CMAKE_SOURCE_DIR}/sol/memallocfree3.c
            ${CMAKE_SOURCE_DIR}/sol/monitor.c
            ${CMAKE_SOURCE_DIR}/sol/murH.c
            ${CMAKE_SOURCE_DIR}/sol/nearfield_c.c
            ${CMAKE_SOURCE_DIR}/sol/outputChars.c
            ${CMAKE_SOURCE_DIR}/sol/outputCoupling.c
            ${CMAKE_SOURCE_DIR}/sol/outputCross.c
            ${CMAKE_SOURCE_DIR}/sol/outputSpara.c
            ${CMAKE_SOURCE_DIR}/sol/outputZin.c
            ${CMAKE_SOURCE_DIR}/sol/pbcx.c
            ${CMAKE_SOURCE_DIR}/sol/pbcy.c
            ${CMAKE_SOURCE_DIR}/sol/pbcz.c
            ${CMAKE_SOURCE_DIR}/sol/plot3dGeom.c
            ${CMAKE_SOURCE_DIR}/sol/pmlEx.c
            ${CMAKE_SOURCE_DIR}/sol/pmlEy.c
            ${CMAKE_SOURCE_DIR}/sol/pmlEz.c
            ${CMAKE_SOURCE_DIR}/sol/pmlHx.c
            ${CMAKE_SOURCE_DIR}/sol/pmlHy.c
            ${CMAKE_SOURCE_DIR}/sol/pmlHz.c
            ${CMAKE_SOURCE_DIR}/sol/setup.c
            ${CMAKE_SOURCE_DIR}/sol/setup_vector.c
            ${CMAKE_SOURCE_DIR}/sol/setupDft.c
            ${CMAKE_SOURCE_DIR}/sol/setupDispersion.c
            ${CMAKE_SOURCE_DIR}/sol/setupId.c
            ${CMAKE_SOURCE_DIR}/sol/setupMurHx.c
            ${CMAKE_SOURCE_DIR}/sol/setupMurHy.c
            ${CMAKE_SOURCE_DIR}/sol/setupMurHz.c
            ${CMAKE_SOURCE_DIR}/sol/setupPml.c
            ${CMAKE_SOURCE_DIR}/sol/setupPmlEx.c
            ${CMAKE_SOURCE_DIR}/sol/setupPmlEy.c
            ${CMAKE_SOURCE_DIR}/sol/setupPmlEz.c
            ${CMAKE_SOURCE_DIR}/sol/setupPmlHx.c
            ${CMAKE_SOURCE_DIR}/sol/setupPmlHy.c
            ${CMAKE_SOURCE_DIR}/sol/setupPmlHz.c
            ${CMAKE_SOURCE_DIR}/sol/setupSize.c
            ${CMAKE_SOURCE_DIR}/sol/updateEx.c
            ${CMAKE_SOURCE_DIR}/sol/updateEy.c
            ${CMAKE_SOURCE_DIR}/sol/updateEz.c
            ${CMAKE_SOURCE_DIR}/sol/updateHx.c
            ${CMAKE_SOURCE_DIR}/sol/updateHy.c
            ${CMAKE_SOURCE_DIR}/sol/updateHz.c
            ${CMAKE_SOURCE_DIR}/sol/updateTpa.c
            ${CMAKE_SOURCE_DIR}/sol/utils.c
            ${CMAKE_SOURCE_DIR}/sol/vfeed.c
            ${CMAKE_SOURCE_DIR}/sol/vpoint.c
            ${CMAKE_SOURCE_DIR}/sol/writeout.c
        )

        #file(GLOB MPI_SOURCES "mpi/*.c")
        #target_compile_definitions(ofd_mpi PRIVATE _MPI)
        add_executable(ofd_mpi ${SOURCES3} ${MPI_SOURCES} src/mpi_Main.c)
        if(MSVC)
            # MSVC の既定スタック 1MB では FDTD ループが不足する (CPU 版と同じ 16MB)
            target_link_options(ofd_mpi PRIVATE /STACK:16777216)
        endif()

        # Include directories for header files
        target_include_directories(ofd_mpi PUBLIC "${PROJECT_SOURCE_DIR}/include")

        #target_link_libraries(ofd_mpi PRIVATE MPI::MPI_C OpenMP::OpenMP_C m)
        target_link_libraries(ofd_mpi PRIVATE OpenMP::OpenMP_C Threads::Threads ${MATH_LIB})
        target_link_libraries(ofd_mpi PRIVATE MPI::MPI_C HDF5::HDF5)
    else ()
        add_executable(ofd ${SOURCES} src/sol_Main.c)
        if(MSVC)
            # MSVC の既定スタック 1MB では FDTD ループが不足する (Linux は 8MB)
            target_link_options(ofd PRIVATE /STACK:16777216)
        endif()
        #target_link_libraries(ofd glfw)
        #target_link_libraries(ofd OpenGL::GL)

        # Include directories for header files
        target_include_directories(ofd PUBLIC "${PROJECT_SOURCE_DIR}/include")
        #target_link_libraries(ofd ${CMAKE_DL_LIBS})
        #target_link_libraries(ofd ${CMAKE_DL_LIBS})
        # Link OpenMP libraries to the target
        if(OpenMP_C_FOUND)
            #target_link_libraries(ofd PRIVATE OpenMP::OpenMP_C m)
            target_link_libraries(ofd PRIVATE OpenMP::OpenMP_C ${MATH_LIB} HDF5::HDF5)
            #target_link_libraries(ofd PRIVATE OpenMP::OpenMP_CXX m)
        else()
            #target_link_libraries(ofd PRIVATE m)
            target_link_libraries(ofd PRIVATE ${MATH_LIB} HDF5::HDF5)
        endif()

        # ターゲットのオブジェクトディレクトリを設定
        set_target_properties(ofd PROPERTIES
            OBJECT_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/obj"
        )
    endif()
endif()

option(WITH_POST "Enable Prepost Tool" ON)
if (WITH_POST)
    file(GLOB POST_SOURCES "post/*.c")
    set(SOURCES3
        ${CMAKE_SOURCE_DIR}/sol/nearfield_c.c
        ${CMAKE_SOURCE_DIR}/sol/farfield.c
        ${CMAKE_SOURCE_DIR}/sol/outputCoupling.c
        ${CMAKE_SOURCE_DIR}/sol/utils.c
        ${CMAKE_SOURCE_DIR}/sol/ev3d.c
    )

    add_executable(ofd_post ${POST_SOURCES} ${SOURCES3} src/post_Main.c)
    if(MSVC)
        target_link_options(ofd_post PRIVATE /STACK:16777216)
    endif()

    # Include directories for header files
    target_include_directories(ofd_post PUBLIC "${PROJECT_SOURCE_DIR}/include")

    #target_link_libraries(ofd_post PRIVATE OpenMP::OpenMP_C m)
    target_link_libraries(ofd_post PRIVATE OpenMP::OpenMP_C ${MATH_LIB} HDF5::HDF5)

endif()

# ── ユニットテスト (CTest) ─────────────────────────────────────────
# ソルバー本体を動かさずに検証できる純粋なロジックだけを対象にする。
# E2E の検証 (dipole スモーク / TPA / RCS) は CI のスクリプトが担当し、
# ここはその下の層 (波形・DFT・形状判定・複素数演算) を固定する。
#
# 注意 : テストは tests/ に置くこと。sol/ に .c を足すと CPU ビルドは
# file(GLOB) で通るが CUDA (SOURCES2) / MPI (SOURCES3) は手書きリストなので
# 静かにリンクエラーになる (.claude/rules/build-targets.md)。
#
# 対象にしているのは ofd.h のグローバル状態を必要としない翻訳単位のみ:
#   sol/utils.c sol/vfeed.c sol/ingeometry.c sol/geomlines.c
#   include/complex.h include/finc.h (ヘッダ内 static inline)
# HDF5 の構成検査用の小さな道具 (data/sample/hdf5_layout_check.sh が使う)。
#
# 検査は本来 h5ls で足りるが、h5ls は hdf5-tools が入っている環境にしか無い。
# CI の Windows ジョブは vcpkg の静的ビルドを使うのでツール類が PATH に来ず、
# **Windows と macOS では HDF5 の中身がまったく検証されていなかった**。
# この道具はソルバーと同じ HDF5 ライブラリをリンクするだけなので、
# HDF5 でビルドできる環境なら必ず動く。
#
# tools/ に置いてあるのは意図的。sol/ に .c を足すと CPU ビルド
# (file(GLOB sol/*.c)) にだけ入り、手書きリストの CUDA (SOURCES2) と
# MPI (SOURCES3) が静かにリンクエラーになる
# (.claude/rules/build-targets.md)。
add_executable(ofd_h5check ${CMAKE_SOURCE_DIR}/tools/h5check.c)
target_link_libraries(ofd_h5check PRIVATE HDF5::HDF5)

option(WITH_TESTS "Build unit tests (CTest)" ON)
if (WITH_TESTS)
    enable_testing()

    set(TEST_SOURCES
        ${CMAKE_SOURCE_DIR}/tests/test_main.c
        ${CMAKE_SOURCE_DIR}/tests/test_complex.c
        ${CMAKE_SOURCE_DIR}/tests/test_finc.c
        ${CMAKE_SOURCE_DIR}/tests/test_utils.c
        ${CMAKE_SOURCE_DIR}/tests/test_vfeed.c
        ${CMAKE_SOURCE_DIR}/tests/test_ingeometry.c
        ${CMAKE_SOURCE_DIR}/tests/test_geomlines.c
        ${CMAKE_SOURCE_DIR}/tests/test_setupid.c
        ${CMAKE_SOURCE_DIR}/tests/test_farfield.c
        ${CMAKE_SOURCE_DIR}/tests/test_outputzin.c
        ${CMAKE_SOURCE_DIR}/tests/test_outputspara.c
        ${CMAKE_SOURCE_DIR}/tests/test_outputcoupling.c
        ${CMAKE_SOURCE_DIR}/tests/test_outputcross.c
        ${CMAKE_SOURCE_DIR}/tests/test_dispersion.c
        ${CMAKE_SOURCE_DIR}/tests/test_pml.c
        ${CMAKE_SOURCE_DIR}/tests/test_mur.c
        ${CMAKE_SOURCE_DIR}/tests/test_pbc.c
        ${CMAKE_SOURCE_DIR}/tests/test_feedload.c
        ${CMAKE_SOURCE_DIR}/tests/test_update.c
        ${CMAKE_SOURCE_DIR}/tests/test_observe.c
        ${CMAKE_SOURCE_DIR}/tests/test_setup.c
        ${CMAKE_SOURCE_DIR}/tests/test_input.c
        ${CMAKE_SOURCE_DIR}/tests/test_tpa.c
        ${CMAKE_SOURCE_DIR}/tests/test_size.c
        ${CMAKE_SOURCE_DIR}/tests/test_vector.c
        ${CMAKE_SOURCE_DIR}/tests/test_outfile.c
        ${CMAKE_SOURCE_DIR}/tests/test_alloc.c
        ${CMAKE_SOURCE_DIR}/tests/test_monitor.c
        ${CMAKE_SOURCE_DIR}/tests/test_plot3d.c
        ${CMAKE_SOURCE_DIR}/tests/test_hdf5.c
        ${CMAKE_SOURCE_DIR}/tests/test_post.c
        ${CMAKE_SOURCE_DIR}/tests/test_postdata.c
        ${CMAKE_SOURCE_DIR}/tests/test_readhdf5.c
        ${CMAKE_SOURCE_DIR}/tests/test_ev2d.c
        ${CMAKE_SOURCE_DIR}/tests/test_postplot.c
        ${CMAKE_SOURCE_DIR}/tests/test_ev3dlib.c
        ${CMAKE_SOURCE_DIR}/tests/test_solve.c
        ${CMAKE_SOURCE_DIR}/tests/test_datalib.c
    )

    # テスト対象の実装 (グローバル状態に依存しない自己完結した翻訳単位)
    set(TEST_TARGET_SOURCES
        ${CMAKE_SOURCE_DIR}/sol/utils.c
        ${CMAKE_SOURCE_DIR}/sol/vfeed.c
        ${CMAKE_SOURCE_DIR}/sol/ingeometry.c
        ${CMAKE_SOURCE_DIR}/sol/geomlines.c
        ${CMAKE_SOURCE_DIR}/sol/setupId.c
        ${CMAKE_SOURCE_DIR}/sol/farfield.c
        ${CMAKE_SOURCE_DIR}/sol/nearfield_c.c
        ${CMAKE_SOURCE_DIR}/sol/outputZin.c
        ${CMAKE_SOURCE_DIR}/sol/outputSpara.c
        ${CMAKE_SOURCE_DIR}/sol/outputCoupling.c
        ${CMAKE_SOURCE_DIR}/sol/outputCross.c
        ${CMAKE_SOURCE_DIR}/sol/outputChars.c
        ${CMAKE_SOURCE_DIR}/sol/outputHdf5.c
        ${CMAKE_SOURCE_DIR}/sol/cputime.c
        ${CMAKE_SOURCE_DIR}/sol/setupDispersion.c
        ${CMAKE_SOURCE_DIR}/sol/dispersionEx.c
        ${CMAKE_SOURCE_DIR}/sol/dispersionEy.c
        ${CMAKE_SOURCE_DIR}/sol/dispersionEz.c
        ${CMAKE_SOURCE_DIR}/sol/setupPml.c
        ${CMAKE_SOURCE_DIR}/sol/setupPmlEx.c
        ${CMAKE_SOURCE_DIR}/sol/setupPmlEy.c
        ${CMAKE_SOURCE_DIR}/sol/setupPmlEz.c
        ${CMAKE_SOURCE_DIR}/sol/setupPmlHx.c
        ${CMAKE_SOURCE_DIR}/sol/setupPmlHy.c
        ${CMAKE_SOURCE_DIR}/sol/setupPmlHz.c
        ${CMAKE_SOURCE_DIR}/sol/pmlEx.c
        ${CMAKE_SOURCE_DIR}/sol/pmlEy.c
        ${CMAKE_SOURCE_DIR}/sol/pmlEz.c
        ${CMAKE_SOURCE_DIR}/sol/pmlHx.c
        ${CMAKE_SOURCE_DIR}/sol/pmlHy.c
        ${CMAKE_SOURCE_DIR}/sol/pmlHz.c
        ${CMAKE_SOURCE_DIR}/sol/murH.c
        ${CMAKE_SOURCE_DIR}/sol/setupMurHx.c
        ${CMAKE_SOURCE_DIR}/sol/setupMurHy.c
        ${CMAKE_SOURCE_DIR}/sol/setupMurHz.c
        ${CMAKE_SOURCE_DIR}/sol/pbcx.c
        ${CMAKE_SOURCE_DIR}/sol/pbcy.c
        ${CMAKE_SOURCE_DIR}/sol/pbcz.c
        ${CMAKE_SOURCE_DIR}/sol/input2.c
        ${CMAKE_SOURCE_DIR}/sol/efeed.c
        ${CMAKE_SOURCE_DIR}/sol/eload.c
        ${CMAKE_SOURCE_DIR}/sol/updateEx.c
        ${CMAKE_SOURCE_DIR}/sol/updateEy.c
        ${CMAKE_SOURCE_DIR}/sol/updateEz.c
        ${CMAKE_SOURCE_DIR}/sol/updateHx.c
        ${CMAKE_SOURCE_DIR}/sol/updateHy.c
        ${CMAKE_SOURCE_DIR}/sol/updateHz.c
        ${CMAKE_SOURCE_DIR}/sol/setupDft.c
        ${CMAKE_SOURCE_DIR}/sol/dftNear3d.c
        ${CMAKE_SOURCE_DIR}/sol/vpoint.c
        ${CMAKE_SOURCE_DIR}/sol/average.c
        ${CMAKE_SOURCE_DIR}/sol/setup.c
        ${CMAKE_SOURCE_DIR}/sol/setup_vector.c
        ${CMAKE_SOURCE_DIR}/sol/input_data.c
        ${CMAKE_SOURCE_DIR}/sol/updateTpa.c
        ${CMAKE_SOURCE_DIR}/sol/setupSize.c
        ${CMAKE_SOURCE_DIR}/sol/writeout.c
        ${CMAKE_SOURCE_DIR}/post/readout.c
        ${CMAKE_SOURCE_DIR}/post/calcFar1d.c
        ${CMAKE_SOURCE_DIR}/post/calcFar2d.c
        ${CMAKE_SOURCE_DIR}/post/calcNear1d.c
        ${CMAKE_SOURCE_DIR}/post/calcNear2d.c
        ${CMAKE_SOURCE_DIR}/post/planewave.c
        ${CMAKE_SOURCE_DIR}/post/post_data.c
        ${CMAKE_SOURCE_DIR}/post/readhdf5.c
        ${CMAKE_SOURCE_DIR}/post/ev2d.c
        ${CMAKE_SOURCE_DIR}/post/ev2dlib.c
        ${CMAKE_SOURCE_DIR}/post/plot2dFeed.c
        ${CMAKE_SOURCE_DIR}/post/plot2dPoint.c
        ${CMAKE_SOURCE_DIR}/post/plot2dFreq0.c
        ${CMAKE_SOURCE_DIR}/post/outputNear2d.c
        ${CMAKE_SOURCE_DIR}/post/plot2dNear2d0.c
        ${CMAKE_SOURCE_DIR}/post/plot3dNear2d0.c
        ${CMAKE_SOURCE_DIR}/post/ev3dlib.c
        ${CMAKE_SOURCE_DIR}/sol/memallocfree1.c
        ${CMAKE_SOURCE_DIR}/sol/initfield.c
        ${CMAKE_SOURCE_DIR}/sol/solve.c
        ${CMAKE_SOURCE_DIR}/sol/memallocfree2.c
        ${CMAKE_SOURCE_DIR}/sol/memallocfree3.c
        ${CMAKE_SOURCE_DIR}/sol/monitor.c
        ${CMAKE_SOURCE_DIR}/sol/plot3dGeom.c
        ${CMAKE_SOURCE_DIR}/sol/ev3d.c
        ${CMAKE_SOURCE_DIR}/datalib/ofd_datalib.c
    )

    add_executable(ofd_tests ${TEST_SOURCES} ${TEST_TARGET_SOURCES})
    if(MSVC)
        target_link_options(ofd_tests PRIVATE /STACK:16777216)
    endif()
    target_include_directories(ofd_tests PUBLIC
        "${PROJECT_SOURCE_DIR}/include"
        "${PROJECT_SOURCE_DIR}/tests"
        "${PROJECT_SOURCE_DIR}/datalib")
    target_link_libraries(ofd_tests PRIVATE ${MATH_LIB} HDF5::HDF5)

    # テスト名は tests/test_main.c のテーブルと対応している。
    # 1 件ずつ add_test することで、どれが落ちたか CTest の出力で分かる。
    foreach(t complex finc utils vfeed ingeometry geomlines setupid farfield outputzin outputspara outputcoupling outputcross dispersion pml mur pbc feedload update observe setup input tpa size vector outfile alloc monitor plot3d hdf5 post postdata readhdf5 ev2d postplot ev3dlib solve datalib)
        add_test(NAME ${t} COMMAND ofd_tests ${t})
    endforeach()
    # 同じ名前の time_series_data.h5 を書いて消すので、ctest -j でも同時に走らせない
    set_tests_properties(hdf5 readhdf5 solve PROPERTIES RESOURCE_LOCK time_series_data.h5)

    # datalib (.ofd を作る C API)。上限を超えた呼び出しは exit(1) するので、
    # 1 件ずつ別プロセスで確かめる (名前は tests/datalib_error.c と対応)
    add_executable(ofd_datalib_error
        ${CMAKE_SOURCE_DIR}/tests/datalib_error.c
        ${CMAKE_SOURCE_DIR}/datalib/ofd_datalib.c)
    target_include_directories(ofd_datalib_error PRIVATE "${PROJECT_SOURCE_DIR}/datalib")
    target_link_libraries(ofd_datalib_error PRIVATE ${MATH_LIB})
    foreach(t material dispersion geometry geometry8 feed load point far1d near1d near2d
              xsection1 ysection1 zsection1 xdivision1 ydivision1 zdivision1
              xsection ysection zsection xdivision ydivision zdivision
              near1d_name near2d_name mesh_x mesh_y mesh_z open)
        add_test(NAME datalib_error_${t} COMMAND ofd_datalib_error ${t})
    endforeach()

    # datalib のサンプル (data/sample/datalib_check.sh がソルバーまで通す)
    foreach(n 1 2 3)
        add_executable(datalib_sample${n}
            ${CMAKE_SOURCE_DIR}/datalib/sample${n}.c
            ${CMAKE_SOURCE_DIR}/datalib/ofd_datalib.c)
        target_link_libraries(datalib_sample${n} PRIVATE ${MATH_LIB})
    endforeach()
endif()

#option(WITH_TOOL "Enable Convert Tool" ON)
#if (WITH_TOOL)
#    # Siloライブラリを探す
#    find_package(Silo REQUIRED)
#    if(Silo_FOUND)
#      file(GLOB CONVERT_SOURCES "utils/*.c")
#      set(SOURCES4
#            ${CMAKE_SOURCE_DIR}/sol/geomlines.c
#            ${CMAKE_SOURCE_DIR}/sol/input2.c
#            ${CMAKE_SOURCE_DIR}/sol/input_data.c
#            ${CMAKE_SOURCE_DIR}/sol/ingeometry.c
#            ${CMAKE_SOURCE_DIR}/sol/utils.c
#      )
#
#      add_executable(ofd_to_silo ${SOURCES4} ${CONVERT_SOURCES})
#      # Include directories for header files
#      target_include_directories(ofd_to_silo PUBLIC "${PROJECT_SOURCE_DIR}/include" ${Silo_INCLUDE_DIRS})
#
#      target_link_libraries(ofd_to_silo PRIVATE OpenMP::OpenMP_C HDF5::HDF5 ${Silo_LIBRARIES} m)
#    else()
#      message(FATAL_ERROR "Silo library not found")
#    endif()
#
#endif()

