"""
input_data.py
"""

import math
import numpy as np

# 計算の内容を変えるが、Python版が対応していないキー(無視すると違う計算になる)
_UNSUPPORTED = ('tpa', 'waveamp')

# 物体形状の番号 (sol/ingeometry.c と同じ14種類)
_SHAPES = (1, 2, 11, 12, 13, 31, 32, 33, 41, 42, 43, 51, 52, 53)

# 定数
def const():
    Parm = {}
    Parm['C']    = 2.99792458e8                      # 真空の光速
    Parm['MU0']  = 4 * math.pi * 1e-7                # 真空の透磁率
    Parm['EPS0'] = 1 / (Parm['C']**2 * Parm['MU0'])  # 真空の誘電率
    Parm['ETA0'] = Parm['C'] * Parm['MU0']           # 真空の波動インピーダンス
    Parm['EPS']  = 1e-6                              # 無次元微小量
    Parm['PEC']  = 1                                 # PEC(完全導体)

    return Parm

# データ入力 (入力データに誤りがあれば ValueError)
def read(fn, Parm):

    # error code
    ierr = 0
    errmsg = "*** invalid %s data : line %d"

    # パラメーター追加
    Parm['title']      = ''
    Parm['source']     = 0
    Parm['planewave']  = [0] * 3
    Parm['rfeed']      = 0
    Parm['abc']        = [0] * 4
    Parm['pbc']        = [0] * 3
    Parm['prop']       = 0
    Parm['solver']     = [3000, 50, 1e-3]
    Parm['dt']         = 0
    Parm['tw']         = 0
    Parm['plot3dgeom'] = 0 

    # 配列宣言
    Xn = None
    Yn = None
    Zn = None
    Freq1 = None
    Freq2 = None

    # 予め全体を読み込む
    # (UTF-8以外の文字は題名とコメントにしか現れないので読み替える)
    with open(fn, 'rt', encoding='utf-8', errors='replace') as fp:
        tlines = fp.readlines()

    # 先頭の空行とコメント行は飛ばす (C版と同じ)
    nhead = 0
    while (nhead < len(tlines)) and (tlines[nhead].strip() == '' or tlines[nhead].startswith('#')):
        nhead += 1
    header = tlines[nhead] if nhead < len(tlines) else ''
    tlines = tlines[nhead + 1:]

    # ヘッダー処理
    d = header.strip().split()
    if (len(d) < 3) or (d[0] != 'OpenFDTD'):
        raise ValueError('*** Not OpenFDTD data : %s' % fn)
    version = (100 * int(d[1])) + int(d[2])
    if version < 400:
        raise ValueError('*** version of data is old : %s.%s < 4.0' % (d[1], d[2]))

    # 配列の大きさを調べる
    nmaterial = 2
    ngeometry = 0
    nfeed = 0
    ninductor = 0
    npoint = 0
    for tline in tlines:
        d = tline.split()
        if (len(d) > 0) and (d[0] == 'end'):
            break
        elif (len(d) < 3) or (d[1] != '='):
            continue
        elif d[0] == 'material':
            nmaterial += 1
        elif d[0] == 'geometry':
            ngeometry += 1
        elif d[0] == 'feed':
            nfeed += 1
        elif (d[0] == 'load') and (len(d) > 7):
            if d[6][0].upper() in 'RC':
                # RとCは等価な物性値を持つ物体と考える
                nmaterial += 1
                ngeometry += 1
            elif d[6][0].upper() == 'L':
                ninductor += 1
        elif d[0] == 'point':
            npoint += 1

    # 観測点1+/1-を追加
    if npoint > 0:
        npoint += 2
    #print(nmaterial, ngeometry, nfeed, ninductor, npoint)

    # 配列作成
    iMaterial  = np.zeros( nmaterial,      'i4')  # m
    fMaterial  = np.zeros((nmaterial, 11), 'f8')  # epsr, esgm, amur, msg, ... 
    iGeometry  = np.zeros((ngeometry,  2), 'i4')  # m, shape
    fGeometry  = np.zeros((ngeometry,  8), 'f8')  # x1, x2, y1, y2, z1, z2, ...
    iFeed      = np.zeros((nfeed,      4), 'i4')  # idir, i, j, k
    fFeed      = np.zeros((nfeed,      9), 'f8')  # x, y, z, v, delay, z0, dx, dy, dz
    iInductor  = np.zeros((ninductor,  4), 'i4')  # idir, i, j, k
    fInductor  = np.zeros((ninductor, 10), 'f8')  # x, y, z, dx, dy, dz, L, ...
    iPoint     = np.zeros((npoint,     4), 'i4')  # idir, i, j, k
    fPoint     = np.zeros((npoint,     6), 'f8')  # x, y, z, dx, dy, dz

    # 物性値、0=真空、1=PEC
    iMaterial[0:2] = 1
    fMaterial[0:2, 0] = [1] * 2  # epsr
    fMaterial[0:2, 2] = [1] * 2  # amur
    #print(iMaterial, fMaterial)

    # データ本体
    nmaterial = 2
    ngeometry = 0
    nfeed = 0
    ninductor = 0
    npoint = 0
    iline = nhead + 1
    loads = []  # R/C
    for tline in tlines:
        # 行番号
        iline += 1

        # token分解
        d = tline.strip().split()  #;print(d)
        
        # check
        if len(d) == 0:  # 空行は飛ばす
            continue
        elif d[0].startswith('#'):  # コメント行は飛ばす
            continue
        elif (d[0] == 'end'):  # end行で終了
            break
        elif (len(d) < 3):  # データ数3個未満は飛ばす
            continue
        elif (d[1] != "="):  # 第2データが=以外は飛ばす
            continue

        # keyword
        key = d[0]  #;print(key)

        # データ配列=3番目以降
        p = d[2:]  #;print(p)

        # 対応していないキー
        if key in _UNSUPPORTED:
            print("*** %s is not supported in Python version : line %d" % (key, iline))
            ierr = 1
            continue

        # キーワードによる場合分け
        if key == "title":
            Parm['title'] = tline.split('=', 1)[1].strip()  #;print(Parm['title'])
        elif key == 'xmesh':
            Nx, Xn = _makemesh(p)
        elif key == 'ymesh':
            Ny, Yn = _makemesh(p)
        elif key == 'zmesh':
            Nz, Zn = _makemesh(p)
        elif key == 'material':
            if (len(p) > 4):
                #print(p)
                iMaterial[nmaterial] = 2 if p[0] == '2' else 1  # 1と2以外は真空 (C版と同じ)
                fMaterial[nmaterial, 0:4] = [1, 0, 1, 0]
                if   p[0] == '1':  # 通常媒質
                    fMaterial[nmaterial, 0] = float(p[1])
                    fMaterial[nmaterial, 1] = float(p[2])
                    fMaterial[nmaterial, 2] = float(p[3])
                    fMaterial[nmaterial, 3] = float(p[4])
                elif p[0] == '2':  # 分散性媒質
                    fMaterial[nmaterial, 4:8] = [float(pos) for pos in p[1:5]]
                epsr, esgm, amur, msgm, einf = fMaterial[nmaterial, 0:5]
                if (epsr <= 0) or (esgm < 0) or (amur <= 0) or (msgm < 0) or ((p[0] == '2') and (einf <= 0)):
                    print(errmsg % (key, iline))
                    ierr = 1
                nmaterial += 1
            else:
                print(errmsg % (key, iline))
                ierr = 1
        elif key == 'geometry':
            ng = 8 if (len(p) > 1) and (int(p[1]) > 30) else 6  # 座標データの数
            if len(p) >= 2 + ng:
                iGeometry[ngeometry, :] = [int(p[0]), int(p[1])]
                if int(p[1]) not in _SHAPES:
                    print("*** invalid geometry shape %s : line %d" % (p[1], iline))
                    ierr = 1
                fGeometry[ngeometry, 0:ng] = [float(pos) for pos in p[2:2 + ng]]
                ngeometry += 1
            else:
                print(errmsg % (key, iline))
                ierr = 1
        elif key== "feed":
            if len(p) > 6:
                iFeed[nfeed, 0] = ['X', 'Y', 'Z'].index(p[0].upper())
                fFeed[nfeed, 0:3] = [float(p[1]), float(p[2]), float(p[3])]
                fFeed[nfeed, 3:5] = [float(p[4]), float(p[5])]
                fFeed[nfeed, 5] = float(p[6])
                nfeed += 1
            else:
                print(errmsg % (key, iline))
                ierr = 1
        elif key == "planewave":
            if len(p) > 2:
                Parm['source'] = 1
                Parm['planewave'][0:3] = [float(p[0]), float(p[1]), int(p[2])]
                if Parm['planewave'][2] not in (1, 2):  # V/H偏波
                    print(errmsg % (key, iline))
                    ierr = 1
            else:
                print(errmsg % (key, iline))
                ierr = 1
        elif key == "point":
            if len(p) > 3:
                iPoint[npoint, 0] = ['X', 'Y', 'Z'].index(p[0].upper())
                fPoint[npoint, 0:3] = [float(p[1]), float(p[2]), float(p[3])]
                if (npoint == 0) and (len(p) > 4):
                    # ポート1の伝搬方向=0...5)
                    Parm['prop'] = ['+X', '-X', '+Y', '-Y', '+Z', '-Z'].index(p[4])
                npoint += 1
            else:
                print(errmsg % (key, iline))
                ierr = 1
        elif key == "load":
            #print(p)
            if len(p) > 5:
                idir = ['X', 'Y', 'Z'].index(p[0].upper())  # 0/1/2
                pos = [float(p[1]), float(p[2]), float(p[3])]  # (X,Y,Z)
                RCL = p[4][0].upper()  # 'R'/'C'/'L'
                zload = float(p[5])
                # C=0とL=0は計算できない。R=0は短絡
                if (RCL not in 'RCL') or ((RCL in 'CL') and (zload == 0)):
                    print(errmsg % (key, iline))
                    ierr = 1
                elif RCL in 'RC':
                    loads.append(((90 if (RCL == 'R') else 93) + idir, pos, zload))
                else:
                    # inductor
                    iInductor[ninductor, 0] = idir
                    fInductor[ninductor, 0:3] = pos
                    fInductor[ninductor, 6] = zload  # L
                    ninductor += 1
            else:
                print(errmsg % (key, iline))
                ierr = 1
        elif key == "rfeed":
            Parm['rfeed'] = float(p[0])
        elif key == "abc":
            if   (p[0] == "0"):
                Parm['abc'] = [0] * 4
            elif (p[0] == "1") and (len(p) > 3):
                Parm['abc'] = [1, int(p[1]), float(p[2]), float(p[3])]
            else:
                print(errmsg % (key, iline))
                ierr = 1
        elif key == "pbc":
            if len(p) > 2:
                Parm['pbc'] = [int(p[0]), int(p[1]), int(p[2])]
            else:
                print(errmsg % (key, iline))
                ierr = 1
        elif key == "frequency1":
            if len(p) > 2:
                [f0, f1, fdiv] = [float(p[0]), float(p[1]), int(p[2])]
                if fdiv >= 0:
                    df = (f1 - f0) / fdiv if (fdiv > 0) else 0
                    Freq1 = np.empty(fdiv + 1, np.float64)
                    for i in range(fdiv + 1):
                        Freq1[i] = f0 + (i * df)
                else:
                    print(errmsg % (key, iline))
                    ierr = 1
            else:  # C版と同じく、その行がないものとして続ける
                print(errmsg % (key, iline))
        elif key == "frequency2":
            if len(p) > 2:
                [f0, f1, fdiv] = [float(p[0]), float(p[1]), int(p[2])]
                if fdiv >= 0:
                    df = (f1 - f0) / fdiv if (fdiv > 0) else 0
                    Freq2 = np.empty(fdiv + 1, np.float64)
                    for i in range(fdiv + 1):
                        Freq2[i] = f0 + (i * df)
                else:
                    print(errmsg % (key, iline))
                    ierr = 1
            else:
                print(errmsg % (key, iline))
        elif key == "solver":
            if len(p) > 2:
                Parm['solver'] = [int(p[0]), int(p[1]), float(p[2])]
                # 最大反復回数は出力間隔の整数倍に切り上げる (C版と同じ)
                if (Parm['solver'][1] > 0) and (Parm['solver'][0] % Parm['solver'][1]) != 0:
                    Parm['solver'][0] = (Parm['solver'][0] // Parm['solver'][1] + 1) * Parm['solver'][1]
            else:
                print(errmsg % (key, iline))
        elif key == "timestep":
            Parm['dt'] = float(p[0])
        elif key == "pulsewidth":
            Parm['tw'] = float(p[0])
        elif key == "plot3dgeom":
            Parm['plot3dgeom'] = int(p[0])

    # error check

    # Xメッシュ
    if (Xn is None) or (len(Xn) < 2):
        print("*** no xmesh data")
        ierr = 1
    else:
        for i in range(len(Xn) - 1):
            if Xn[i] >= Xn[i + 1]:
                print("*** invalid xmesh data")
                ierr = 1
                break

    # Yメッシュ
    if (Yn is None) or (len(Yn) < 2):
        print("*** no ymesh data")
        ierr = 1
    else :
        for j in range(len(Yn) - 1):
            if Yn[j] >= Yn[j + 1]:
                print("*** invalid ymesh data")
                ierr = 1
                break

    # Zメッシュ
    if (Zn is None) or (len(Zn) < 2):
        print("*** no zmesh data")
        ierr = 1
    else:
        for k in range(len(Zn) - 1):
            if Zn[k] >= Zn[k + 1]:
                print("*** invalid zmesh data")
                ierr = 1
                break

    # 物体形状の物性値番号のチェック
    for n in range(ngeometry):
        m = iGeometry[n, 0]
        if m >= nmaterial:
            print("*** too large material id = %d: geometry #%d" % (m , n + 1))
            ierr = 1

    # R,Cは等価な電気定数を持つ物体に置き換える(形状番号=90...95)
    # 入力の順番によらず、すべての物性値と物体の後に加える (C版と同じ)
    # その他のデータは後で代入する
    for shape, pos, zload in loads:
        iGeometry[ngeometry, :] = [nmaterial, shape]
        fGeometry[ngeometry, 0:3] = pos
        fGeometry[ngeometry, 3] = zload  # R/C
        ngeometry += 1
        nmaterial += 1

    # 給電点と平面波入射はどちらか一方のみ
    if (nfeed == 0) and (Parm['source'] == 0):
        print("*** no source")
        ierr = 1
    if (nfeed >  0) and (Parm['source'] == 1):
        print("*** feed and planewave")
        ierr = 1

    # 収束判定条件
    if (Parm['solver'][0] <= 0) or (Parm['solver'][1] <= 0):
        print("*** invalid solver data")
        ierr = 1

    # 周波数 : どちらも省略できる(その周波数の出力がないだけ。C版と同じ)
    if Freq1 is None:
        Freq1 = np.empty(0, 'f8')
    if Freq2 is None:
        Freq2 = np.empty(0, 'f8')
    # 平面波のパルス幅と基準点は周波数から決める
    if (Parm['source'] == 1) and (len(Freq1) == 0) and (len(Freq2) == 0):
        print("*** planewave requires frequency1 or frequency2")
        ierr = 1

    if ierr:
        raise ValueError('*** invalid input data : %s' % fn)

    # warnings

    # PBCのときはMur-1stのみサポート
    if ((Parm['abc'][0] == 1) and \
        (Parm['pbc'][0] > 0 or Parm['pbc'][1] > 0 or Parm['pbc'][2] > 0)):
        print("*** warning : PBC -> Mur-1st")
        Parm['abc'][0] = 0

    #print(Parm)
    #print(iMaterial)
    #print(fMaterial)
    #print(iGeometry)
    #print(fGeometry)
    #print(iFeed)
    #print(fFeed)
    #print(iPoint)
    #print(fPoint)
    #print(iInductor)
    #print(fInductor)

    return \
    Nx, Ny, Nz, Xn, Yn, Zn, \
    iMaterial, fMaterial, iGeometry, fGeometry, iFeed, fFeed, \
    iPoint, fPoint, iInductor, fInductor, Freq1, Freq2

# (private) 節点データ作成
def _makemesh(p):
    EPS = 1e-12

    # error check
    if len(p) < 3:  # データ数は最低3個
        print('*** number of mesh data < 3')
        return 0, None
    if (len(p) % 2 == 1) and (float(p[0]) > float(p[-1])):
        p = p[::-1]  # 座標が降順なら昇順に変換する

    # 区間配列作成
    pos = np.zeros(0, float)
    div = np.zeros(0, int)
    for i, d in enumerate(p):
        if i % 2 == 0:
            # 区間座標
            if (i > 0) and (abs(float(d) - pos[-1]) < EPS):
                # 区間幅が0ならその区間を削除する
                div = np.delete(div, i // 2 - 1)
                continue
            pos = np.append(pos, float(d))
        else:
            # 区間分割数
            if int(d) <= 0:
                # 区間分割数は正
                print('*** division of mesh <= 0')
                return 0, None
            div = np.append(div, int(d))

    # error check
    if (len(pos) < 2) or (len(div) < 1):
        # 区間座標は最低2個、区間分割数は最低1個必要
        print('*** no valid mesh data')
        return 0, None

    # 節点データ作成
    node = np.array(pos[0], float)  # 最初
    for i in range(len(div)):
        dl = (pos[i + 1] - pos[i]) / div[i]
        node = np.append(node, np.linspace(pos[i] + dl, pos[i + 1], div[i]))
    #print(node)
    
    return len(node) - 1, node
