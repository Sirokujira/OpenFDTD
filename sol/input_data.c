/*
input_data.c

input data
*/

#include "ofd.h"
#include "ofd_prototype.h"

// 1 行の長さとトークン数の上限。以前は行バッファが BUFSIZ で、処理系によって違う
// (glibc 8192 / macOS 1024 / MSVC 512) ため、区間の多い xmesh の行が Windows では
// 途中で切れていた。トークン数が MAXTOKEN に達した行は偶数個になるので
// xmesh / ymesh / zmesh では入力エラーになる
#define MAXLINE  65536
#define MAXTOKEN 4000


int input_data(FILE *fp)
{
	int    ntoken, ngeom, nline;
	int    version = 0;
	int    nxr = 0, nyr = 0, nzr = 0;
	int    *dxr = NULL, *dyr = NULL, *dzr = NULL;
	double *xr = NULL, *yr = NULL, *zr = NULL;
	double *xfeed = NULL, *yfeed = NULL, *zfeed = NULL;
	double *xpoint = NULL, *ypoint = NULL, *zpoint = NULL;
	int    nload = 0;
	double *xload = NULL, *yload = NULL, *zload = NULL, *pload = NULL;
	char   *dload = NULL, *cload = NULL;
	char   prog[MAXLINE];
	char   strline[MAXLINE], strkey[MAXLINE], strsave[MAXLINE];
	char   strprop[MAXLINE];
	char   *token[MAXTOKEN + 1];   // + 1 : tokenize() が書く終端の NULL
	const int array_inc = 10000;		// reduce malloc times
	const char sep[] = " \t";			// separator
	const char errfmt1[] = "*** too many %s data #%d\n";
	const char errfmt2[] = "*** invalid %s data\n";
	const char errfmt3[] = "*** invalid %s data #%d\n";

	// 入力の誤りで途中から返るとき、作業配列を解放してから返す
	// (以前は 41 か所の return 1 がすべて解放せずに返っていた。ソルバーは
	//  直後に終了するので実害は小さいが、ユニットテストや ASan で漏れが出る)。
	// 作業配列はすべて NULL で初期化してあるので、未確保でも free してよい
#define INPUT_FAIL() do { \
		free(xr); free(yr); free(zr); free(dxr); free(dyr); free(dzr); \
		free(xfeed); free(yfeed); free(zfeed); \
		free(xpoint); free(ypoint); free(zpoint); \
		free(dload); free(xload); free(yload); free(zload); free(cload); free(pload); \
		return 1; \
	} while (0)

	// initialize

	NMaterial = 2;  // air + PEC
	Material = (material_t *)malloc(NMaterial * sizeof(material_t));
	for (int64_t m = 0; m < NMaterial; m++) {
		Material[m].type = 1;
		Material[m].epsr = 1;
		Material[m].esgm = 0;
		Material[m].amur = 1;
		Material[m].msgm = 0;
	}

	NGeometry = 0;

	NFeed = 0;
	rFeed = 0;

	IPlanewave = 0;

	NPoint = 0;

	NInductor = 0;

	NTpa = 0;
	Tpa = NULL;
	TpaBeta = NULL;
	WaveAmp = 0;
	WaveOmega = 0;

	// HDF5 出力 (既定はキー省略時に従来と完全に同じ挙動)
	Hdf5Output = 1;
	Hdf5Interval = 0;   // 0 = Solver.nout に従う

	iABC = 0;  // Mur-1st
	PBCx = PBCy = PBCz = 0;

	Dt = 0;
	Tw = 0;

	Solver.maxiter = 3000;
	Solver.nout = 50;
	Solver.converg = 1e-3;

	NFreq1 =
	NFreq2 = 0;

	Plot3dGeom = 0;

	// read

	nline = 0;
	while (fgets(strline, sizeof(strline), fp) != NULL) {
		// skip a empty line
		if (strlen(strline) <= 1) continue;

		// skip a comment line
		if (strline[0] == '#') continue;

		// delete "\n"
		//printf("%zd\n", strlen(strline));
		if (strstr(strline, "\r\n") != NULL) {
			strline[strlen(strline) - 2] = '\0';
		}
		else if ((strstr(strline, "\r") != NULL) || (strstr(strline, "\n") != NULL)) {
			strline[strlen(strline) - 1] = '\0';
		}
		//printf("%zd\n", strlen(strline));

		// "end" -> break
		if (!strncmp(strline, "end", 3)) break;

		// save "strline"
		strcpy(strsave, strline);

		// token ("strline" is destroyed)
		ntoken = tokenize(strline, sep, token, MAXTOKEN);
		//for (int i = 0; i < ntoken; i++) printf("%d %s\n", i, token[i]);

		// check number of data and "=" (exclude header)
		if ((nline > 0) && ((ntoken < 3) || strcmp(token[1], "="))) continue;

		// keyword
		strcpy(strkey, token[0]);

		// input
		if      (nline == 0) {
			strcpy(prog, strkey);
			if (strcmp(prog, "OpenFDTD") && strcmp(prog, "OpenTHFD")) {
				printf("%s\n", "*** not OpenFDTD/OpenTHFD data");
				INPUT_FAIL();
			}
			if (ntoken < 3) {
				printf("%s\n", "*** no version data");
				INPUT_FAIL();
			}
			version = (10 * atoi(token[1])) + atoi(token[2]);
			nline++;
		}
		else if (!strcmp(strkey, "title")) {
			// Title は 256 バイト固定 (行バッファは MAXLINE)。長い title で
			// あふれないよう切り詰める
			strncpy(Title, strchr(strsave, '=') + 2, sizeof(Title) - 1);
			Title[sizeof(Title) - 1] = '\0';
		}
		else if (!strcmp(strkey, "xmesh")) {
			if ((ntoken < 5) || (ntoken % 2 == 0)) {
				printf(errfmt2, strkey);
				INPUT_FAIL();
			}
			nxr = (ntoken - 3) / 2;
			xr = (double *)malloc((nxr + 1) * sizeof(double));
			dxr = (int *)malloc(nxr * sizeof(int));
			sscanf(token[2], "%lf", &xr[0]);
			for (int i = 0; i < nxr; i++) {
				sscanf(token[2 * i + 3], "%d", &dxr[i]);
				sscanf(token[2 * i + 4], "%lf", &xr[i + 1]);
			}
		}
		else if (!strcmp(strkey, "ymesh")) {
			if ((ntoken < 5) || (ntoken % 2 == 0)) {
				printf(errfmt2, strkey);
				INPUT_FAIL();
			}
			nyr = (ntoken - 3) / 2;
			yr = (double *)malloc((nyr + 1) * sizeof(double));
			dyr = (int *)malloc(nyr * sizeof(int));
			sscanf(token[2], "%lf", &yr[0]);
			for (int j = 0; j < nyr; j++) {
				sscanf(token[2 * j + 3], "%d", &dyr[j]);
				sscanf(token[2 * j + 4], "%lf", &yr[j + 1]);
			}
		}
		else if (!strcmp(strkey, "zmesh")) {
			if ((ntoken < 5) || (ntoken % 2 == 0)) {
				printf(errfmt2, strkey);
				INPUT_FAIL();
			}
			nzr = (ntoken - 3) / 2;
			zr = (double *)malloc((nzr + 1) * sizeof(double));
			dzr = (int *)malloc(nzr * sizeof(int));
			sscanf(token[2], "%lf", &zr[0]);
			for (int k = 0; k < nzr; k++) {
				sscanf(token[2 * k + 3], "%d", &dzr[k]);
				sscanf(token[2 * k + 4], "%lf", &zr[k + 1]);
			}
		}
		else if (!strcmp(strkey, "material")) {
			// Ver. 2.1 以前は type の欄が無く "material = εr σ μr σm" (6 トークン)。
			// 以前は一律に 7 トークンを要求していたため、下の旧形式の分岐に
			// 到達できず旧形式の入力がすべて "invalid material" になっていた
			const int legacy = !strcmp(prog, "OpenFDTD") && (version < 22);
			if (ntoken < (legacy ? 6 : 7)) {
				printf(errfmt3, strkey, (int)NMaterial - 1);
				INPUT_FAIL();
			}
			if (NMaterial % array_inc == 2) {   // 2 : initial set (air + PEC)
				Material = (material_t *)realloc(Material, (NMaterial + array_inc) * sizeof(material_t));
			}

			if (NMaterial >= MAXMATERIAL) {
				printf(errfmt1, strkey, (int)NMaterial - 1);
				INPUT_FAIL();
			}

			int type = 1;
			double epsr = 1, esgm = 0, amur = 1, msgm = 0;
			double einf = 0, ae = 0, be = 0, ce = 0;
			if (!strcmp(prog, "OpenFDTD") && (version < 22)) {
				type = 1;
				epsr = atof(token[2]);
				esgm = atof(token[3]);
				amur = atof(token[4]);
				msgm = atof(token[5]);
			}
			else if (!strcmp(token[2], "1")) {
				type = 1;
				epsr = atof(token[3]);
				esgm = atof(token[4]);
				amur = atof(token[5]);
				msgm = atof(token[6]);
			}
			else if (!strcmp(token[2], "2")) {
				type = 2;
				einf = atof(token[3]);
				ae   = atof(token[4]);
				be   = atof(token[5]);
				ce   = atof(token[6]);
				epsr = 1;
				esgm = 0;
				amur = 1;
				msgm = 0;
			}
			if ((type == 1) && ((epsr <= 0) || (esgm < 0) || (amur <= 0) || (msgm < 0))) {
				printf(errfmt3, strkey, (int)NMaterial - 1);
				INPUT_FAIL();
			}
			else if ((type == 2) && (einf <= 0)) {
				printf(errfmt3, strkey, (int)NMaterial - 1);
				INPUT_FAIL();
			}
			Material[NMaterial].type = type;
			Material[NMaterial].epsr = epsr;
			Material[NMaterial].esgm = esgm;
			Material[NMaterial].amur = amur;
			Material[NMaterial].msgm = msgm;
			Material[NMaterial].einf = einf;
			Material[NMaterial].ae   = ae;
			Material[NMaterial].be   = be;
			Material[NMaterial].ce   = ce;
			NMaterial++;
			//printf("%d\n", NMaterial);
		}
		else if (!strcmp(strkey, "geometry")) {
			if (ntoken < 4) {
				printf(errfmt3, strkey, (int)NGeometry + 1);
				INPUT_FAIL();
			}
			if (NGeometry % array_inc == 0) {
				Geometry = (geometry_t *)realloc(Geometry, (NGeometry + array_inc) * sizeof(geometry_t));
			}
			Geometry[NGeometry].m     = (id_t)atoi(token[2]);
			Geometry[NGeometry].shape = atoi(token[3]);
			switch (Geometry[NGeometry].shape) {
				case 1:
				case 2:
				case 11:
				case 12:
				case 13:
					ngeom = 6;
					break;
				case 31:
				case 32:
				case 33:
				case 41:
				case 42:
				case 43:
				case 51:
				case 52:
				case 53:
					ngeom = 8;
					break;
				default:
					// 未実装の形状コードを黙って受け付けない。
					//
					// 以前はここで ngeom = 0 として素通りさせていたため、
					// 例えば shape = 61 と書くとパラメータが 1 つも読まれない
					// まま NGeometry だけ増え、ingeometry() は 61 を判定
					// できないので **物体がどこにも作られなかった**。
					// それでいてログには "No. of Geometries = 1" と出て
					// "normal end" で終わるので、構造が丸ごと消えている
					// ことに気付けない (実測: shape = 61 にした cube.ofd は
					// geometry 行を消した場合と結果が完全に一致した)。
					//
					// sol/ingeometry.c には 54〜56 と 61〜66 のコードも
					// 書かれているが、まとめてコメントアウトされていて
					// 有効ではない。有効な形状は下の 14 種類:
					//   1 直方体 / 2 楕円体
					//   11,12,13 円柱 (X,Y,Z)
					//   31,32,33 三角柱 (X,Y,Z)
					//   41,42,43 四角錐台 (X,Y,Z)
					//   51,52,53 円錐台 (X,Y,Z)
					printf("*** invalid geometry shape %d (data #%d)\n",
					       Geometry[NGeometry].shape, (int)NGeometry + 1);
					INPUT_FAIL();
			}
			if (ntoken < 4 + ngeom) {
				printf(errfmt3, strkey, (int)NGeometry + 1);
				INPUT_FAIL();
			}
			for (int n = 0; n < ngeom; n++) {
				Geometry[NGeometry].g[n] = atof(token[4 + n]);
			}
			NGeometry++;
		}
		else if (!strcmp(strkey, "name")) {
			;
		}
		else if (!strcmp(strkey, "feed")) {
			if (ntoken > 8) {
				Feed  = (feed_t *)realloc(Feed,  (NFeed + 1) * sizeof(feed_t));
				// 構造体ごと ofd.out に書くので、dir の後ろの隙間 (3 バイト) も 0 にする
				// (未初期化のままだと、同じ入力でもファイルが実行ごとに変わり得る)
				memset(&Feed[NFeed], 0, sizeof(feed_t));
				xfeed = (double *)realloc(xfeed, (NFeed + 1) * sizeof(double));
				yfeed = (double *)realloc(yfeed, (NFeed + 1) * sizeof(double));
				zfeed = (double *)realloc(zfeed, (NFeed + 1) * sizeof(double));
				Feed[NFeed].dir   = (char)toupper((int)token[2][0]);
				xfeed[NFeed]      = atof(token[3]);
				yfeed[NFeed]      = atof(token[4]);
				zfeed[NFeed]      = atof(token[5]);
				Feed[NFeed].volt  = atof(token[6]);
				Feed[NFeed].delay = atof(token[7]);
				Feed[NFeed].z0    = atof(token[8]);
				NFeed++;
			}
			else {
				printf(errfmt3, strkey, NFeed + 1);
				INPUT_FAIL();
			}
		}
		else if (!strcmp(strkey, "planewave")) {
			if (ntoken < 5) {
				printf(errfmt2, strkey);
				INPUT_FAIL();
			}
			IPlanewave = 1;
			Planewave.theta = atof(token[2]);
			Planewave.phi   = atof(token[3]);
			Planewave.pol   = atoi(token[4]);
		}
		else if (!strcmp(strkey, "point")) {
			//if (((NPoint == 0) && (ntoken < 7)) || (ntoken < 6)) {
			if (ntoken < 6) {
				printf(errfmt3, strkey, NPoint + 1);
				INPUT_FAIL();
			}
			Point  = (point_t *)realloc(Point,  (NPoint + 1) * sizeof(point_t));
			xpoint = (double *) realloc(xpoint, (NPoint + 1) * sizeof(double));
			ypoint = (double *) realloc(ypoint, (NPoint + 1) * sizeof(double));
			zpoint = (double *) realloc(zpoint, (NPoint + 1) * sizeof(double));
			Point[NPoint].dir = (char)toupper((int)token[2][0]);
			xpoint[NPoint]    = atof(token[3]);
			ypoint[NPoint]    = atof(token[4]);
			zpoint[NPoint]    = atof(token[5]);
			if (NPoint == 0) {
				// propagation on port #1
				if (ntoken > 6) {
					strcpy(strprop, token[6]);
				}
				else {
					strcpy(strprop, "+X");
				}
			}
			NPoint++;
		}
		else if (!strcmp(strkey, "load")) {
			if (ntoken < 8) {
				printf(errfmt3, strkey, nload + 1);
				INPUT_FAIL();
			}
			dload = (char   *)realloc(dload, (nload + 1) * sizeof(char));
			xload = (double *)realloc(xload, (nload + 1) * sizeof(double));
			yload = (double *)realloc(yload, (nload + 1) * sizeof(double));
			zload = (double *)realloc(zload, (nload + 1) * sizeof(double));
			cload = (char   *)realloc(cload, (nload + 1) * sizeof(char));
			pload = (double *)realloc(pload, (nload + 1) * sizeof(double));
			dload[nload] = (char)toupper((int)token[2][0]);
			xload[nload] = atof(token[3]);
			yload[nload] = atof(token[4]);
			zload[nload] = atof(token[5]);
			cload[nload] = (char)toupper((int)token[6][0]);
			pload[nload] = atof(token[7]);
			nload++;
		}
		else if (!strcmp(strkey, "tpa")) {
			// 二光子吸収 (TPA) : tpa = <material_id> <beta [cm/GW]>
			// 出典 : Honda, Shoji, Amemiya, Opt. Lett. 49, 5811 (2024) (Si: β=424 cm/GW)
			if (ntoken < 4) {
				printf(errfmt3, strkey, NTpa + 1);
				INPUT_FAIL();
			}
			const int    mtpa = atoi(token[2]);
			const double btpa = atof(token[3]);
			if ((mtpa < 0) || (mtpa >= MAXMATERIAL) || (btpa < 0)) {
				printf(errfmt3, strkey, NTpa + 1);
				INPUT_FAIL();
			}
			Tpa = (tpa_t *)realloc(Tpa, (NTpa + 1) * sizeof(tpa_t));
			Tpa[NTpa].m    = (id_t)mtpa;
			Tpa[NTpa].beta = btpa * 1e-11;  // [cm/GW] -> [m/W] (1 cm/GW = 1e-11 m/W)
			NTpa++;
		}
		else if (!strcmp(strkey, "waveamp")) {
			// 平面波 CW 振幅 [V/m] (>0 で波源がガウス微分パルス -> CW 正弦波になる)
			WaveAmp = atof(token[2]);
			if (WaveAmp < 0) {
				printf(errfmt2, strkey);
				INPUT_FAIL();
			}
		}
		else if (!strcmp(strkey, "rfeed")) {
			rFeed = atof(token[2]);
		}
		else if (!strcmp(strkey, "abc")) {
			if      ((ntoken >= 3) && !strncmp(token[2], "0", 1)) {
				iABC = 0;
			}
			else if ((ntoken >= 6) && !strncmp(token[2], "1", 1)) {
				iABC = 1;
				cPML.l = atoi(token[3]);
				cPML.m = atof(token[4]);
				cPML.r0 = atof(token[5]);
			}
			else {
				printf(errfmt2, strkey);
				INPUT_FAIL();
			}
		}
		else if (!strcmp(strkey, "pbc")) {
			if      (ntoken >= 5) {
				PBCx = atoi(token[2]);
				PBCy = atoi(token[3]);
				PBCz = atoi(token[4]);
			}
			else {
				printf(errfmt2, strkey);
				INPUT_FAIL();
			}
		}
		else if (!strcmp(strkey, "frequency1")) {
			if (ntoken > 4) {
				double f0 = atof(token[2]);
				double f1 = atof(token[3]);
				int fdiv = atoi(token[4]);
				if (fdiv < 0) {
					printf(errfmt2, strkey);
					INPUT_FAIL();
				}
				double df = (fdiv > 0) ? (f1 - f0) / fdiv : 0;
				NFreq1 = fdiv + 1;
				Freq1 = (double *)malloc(NFreq1 * sizeof(double));
				for (int n = 0; n < NFreq1; n++) {
					Freq1[n] = f0 + (n * df);
				}
			}
		}
		else if (!strcmp(strkey, "frequency2")) {
			if (ntoken > 4) {
				double f0 = atof(token[2]);
				double f1 = atof(token[3]);
				int fdiv = atoi(token[4]);
				if (fdiv < 0) {
					printf(errfmt2, strkey);
					INPUT_FAIL();
				}
				double df = (fdiv > 0) ? (f1 - f0) / fdiv : 0;
				NFreq2 = fdiv + 1;
				Freq2 = (double *)malloc(NFreq2 * sizeof(double));
				for (int n = 0; n < NFreq2; n++) {
					Freq2[n] = f0 + (n * df);
				}
			}
		}
		else if (!strcmp(prog, "OpenTHFD") && !strcmp(strkey, "frequency")) {
			if (ntoken > 4) {
				double f0 = atof(token[2]);
				double f1 = atof(token[3]);
				int fdiv = atoi(token[4]);
				if (fdiv < 0) {
					printf(errfmt2, strkey);
					INPUT_FAIL();
				}
				double df = (fdiv > 0) ? (f1 - f0) / fdiv : 0;
				NFreq1 = NFreq2 = fdiv + 1;
				Freq1 = (double *)malloc(NFreq1 * sizeof(double));
				Freq2 = (double *)malloc(NFreq2 * sizeof(double));
				for (int n = 0; n < NFreq1; n++) {
					Freq1[n] = Freq2[n] = f0 + (n * df);
				}
			}
		}
		else if (!strcmp(strkey, "solver")) {
			if (ntoken > 4) {
				Solver.maxiter = atoi(token[2]);
				Solver.nout    = atoi(token[3]);
				Solver.converg = atof(token[4]);
				// nout <= 0 は後段の検査で "invalid solver data" にする
				// (ここで剰余をとると 0 除算で落ちる)
				if ((Solver.nout > 0) && (Solver.maxiter % Solver.nout != 0)) {
					Solver.maxiter = (Solver.maxiter / Solver.nout + 1) * Solver.nout;
				}
			}
		}
		else if (!strcmp(strkey, "hdf5")) {
			// hdf5 = <output> [interval]
			//   output   : 0 = HDF5 を出力しない / 1 = 出力する (既定 1)
			//   interval : 瞬時値スナップショットの間隔 [ステップ]
			//              (既定 0 = solver の nout に従う)
			// 表示用の時系列は容量が大きいので、不要なら 0、粗くてよければ
			// interval を大きく取る。省略時は従来と完全に同じ挙動。
			if (ntoken > 2) {
				Hdf5Output = atoi(token[2]);
			}
			if (ntoken > 3) {
				Hdf5Interval = atoi(token[3]);
			}
		}
		else if (!strcmp(strkey, "timestep")) {
			Dt = atof(token[2]);
		}
		else if (!strcmp(strkey, "pulsewidth")) {
			Tw = atof(token[2]);
		}
		else if (!strcmp(strkey, "plot3dgeom")) {
			Plot3dGeom = atoi(token[2]);
		}
	}
/*
	// debug
	//printf("title = %s\n", Title);
	//printf("xmesh = %e", xr[0]); for (int i = 0; i < nxr; i++) printf(" %d %e", dxr[i], xr[i + 1]); printf("\n");
	//printf("ymesh = %e", yr[0]); for (int j = 0; j < nyr; j++) printf(" %d %e", dyr[j], yr[j + 1]); printf("\n");
	//printf("zmesh = %e", zr[0]); for (int k = 0; k < nzr; k++) printf(" %d %e", dzr[k], zr[k + 1]); printf("\n");
	//for (int n = 0; n < NMaterial; n++) if (Material[n].type == 1) printf("material = %d %.3e %.3e %.3e %.3e\n", Material[n].epsr, Material[n].esgm, Material[n].amur, Material[n].msgm);
	//for (int n = 0; n < NMaterial; n++) if (Material[n].type == 2) printf("material = %.3e %.3e %.3e %.3e\n", Material[n].einf, Material[n].ae, Material[n].be, Material[n].ce);
	//for (int n = 0; n < NGeometry; n++) printf("geometry = %d %.3e %.3e %.3e %.3e %.3e %.3e\n", Geometry[n].m, Geometry[n].g[0], Geometry[n].g[1], Geometry[n].g[2], Geometry[n].g[3], Geometry[n].g[4], Geometry[n].g[5]);
	//for (int n = 0; n < NFeed; n++) printf("feed = %c %e %e %e %e\n", Feed[n].dir, xfeed[n], yfeed[n], zfeed[n], Feed[n].volt);
	//for (int n = 0; n < NFreq1; n++) printf("frequency1 = %e\n", Freq1[n]);
	//for (int n = 0; n < NFreq2; n++) printf("frequency2 = %e\n", Freq2[n]);
	//printf("%d %d %e %e\n", iABC, cPML.l, cPML.m, cPML.r0);
	//printf("solver = %d %d %e\n", Solver.maxiter, Solver.nout, Solver.converg);
*/
	// error check

	if (nxr <= 0) {
		printf("%s\n", "*** no xmesh data");
		INPUT_FAIL();
	}
	if (nyr <= 0) {
		printf("%s\n", "*** no ymesh data");
		INPUT_FAIL();
	}
	if (nzr <= 0) {
		printf("%s\n", "*** no zmesh data");
		INPUT_FAIL();
	}
	for (int i = 0; i < nxr; i++) {
		if ((xr[i] >= xr[i + 1]) || (dxr[i] <= 0)) {
			printf("%s\n", "*** invalid xmesh data");
			INPUT_FAIL();
		}
	}
	for (int j = 0; j < nyr; j++) {
		if ((yr[j] >= yr[j + 1]) || (dyr[j] <= 0)) {
			printf("%s\n", "*** invalid ymesh data");
			INPUT_FAIL();
		}
	}
	for (int k = 0; k < nzr; k++) {
		if ((zr[k] >= zr[k + 1]) || (dzr[k] <= 0)) {
			printf("%s\n", "*** invalid zmesh data");
			INPUT_FAIL();
		}
	}
	if (!NFeed && !IPlanewave) {
		printf("%s\n", "*** no source");
		INPUT_FAIL();
	}
	if (NFeed && IPlanewave) {
		printf("%s\n", "*** feed and planewave");
		INPUT_FAIL();
	}
	// 平面波のパルス幅と基準点は周波数から決める (sol/input2.c setup_planewave)
	if (IPlanewave && (NFreq1 <= 0) && (NFreq2 <= 0)) {
		printf("%s\n", "*** planewave requires frequency1 or frequency2");
		INPUT_FAIL();
	}
	// HDF5 の瞬時値スナップショットは Solver.nout ごとにしか出せないので、
	// hdf5 キーの interval はその倍数に切り上げる
	// (solver の maxiter を nout の倍数に丸めているのと同じ扱い)。
	if ((Hdf5Interval > 0) && (Solver.nout > 0) && (Hdf5Interval % Solver.nout != 0)) {
		Hdf5Interval = (Hdf5Interval / Solver.nout + 1) * Solver.nout;
	}

	if ((Solver.maxiter <= 0) || (Solver.nout <= 0)) {
		printf("%s\n", "*** invalid solver data");
		INPUT_FAIL();
	}

	for (int64_t n = 0; n < NGeometry; n++) {
		if (Geometry[n].m >= NMaterial) {
			printf("*** invalid material id of geometry data #%zd\n", n + 1);
			INPUT_FAIL();
		}
	}
	for (int n = 0; n < NFeed; n++) {
		if ((Feed[n].dir != 'X') && (Feed[n].dir != 'Y') && (Feed[n].dir != 'Z')) {
			printf("%s #%d\n", "*** invalid feed direction", n + 1);
			INPUT_FAIL();
		}
	}
	for (int n = 0; n < NPoint; n++) {
		if ((Point[n].dir != 'X') && (Point[n].dir != 'Y') && (Point[n].dir != 'Z')) {
			printf("%s #%d\n", "*** invalid point direction", n + 1);
			INPUT_FAIL();
		}
	}
	for (int n = 0; n < nload; n++) {
		if (((dload[n] != 'X') && (dload[n] != 'Y') && (dload[n] != 'Z')) ||
		    ((cload[n] != 'R') && (cload[n] != 'C') && (cload[n] != 'L'))) {
			printf("*** invalid load parameter #%d\n", n + 1);
			INPUT_FAIL();
		}
	}
	// TPA : material id の範囲チェック (0=真空, 1=PEC, 2〜=ユーザー材料)
	for (int n = 0; n < NTpa; n++) {
		if (Tpa[n].m >= NMaterial) {
			printf("*** invalid tpa material id #%d\n", n + 1);
			INPUT_FAIL();
		}
	}
	// CW 波源 (waveamp) : 平面波専用。角周波数は frequency1 (無ければ frequency2) の先頭値
	if (WaveAmp > 0) {
		if (!IPlanewave) {
			printf("%s\n", "*** waveamp requires planewave");
			INPUT_FAIL();
		}
		if      (NFreq1 > 0) {
			WaveOmega = 2 * PI * Freq1[0];
		}
		else if (NFreq2 > 0) {
			WaveOmega = 2 * PI * Freq2[0];
		}
		else {
			printf("%s\n", "*** waveamp requires frequency1 or frequency2");
			INPUT_FAIL();
		}
	}

	// warnings
/*
	if ((NFreq1 <= 0) && (NFreq2 <= 0)) {
		printf("%s\n", "*** no frequency data");
	}
*/
	// PBC -> Mur-1st
	if ((iABC == 1) && (PBCx || PBCy || PBCz)) {
		printf("%s\n", "*** warning : PBC -> Mur-1st");
		iABC = 0;
	}

	// number of cells
	setup_cells(nxr, nyr, nzr, dxr, dyr, dzr);

	// node
	setup_node(nxr, nyr, nzr, xr, yr, zr, dxr, dyr, dzr);

	// cell center
	setup_center();

	// feed
	if (NFeed) {
		setup_feed(xfeed, yfeed, zfeed);
	}

	// plane wave
	if (IPlanewave) {
		setup_planewave();
	}

	// point
	if (NPoint) {
		setup_point(xpoint, ypoint, zpoint, strprop);
	}

	// load
	if (nload) {
		setup_load(nload, dload, xload, yload, zload, cload, pload, array_inc);
	}

	// fit geometry without thickness
	if (NGeometry) {
		fitgeometry();
	}

	// setup geometry lines (plot)
	if (NGeometry) {
		setup_geomline3d();
	}

	// free
	free(xr);
	free(yr);
	free(zr);
	free(dxr);
	free(dyr);
	free(dzr);
	if (NFeed) {
		free(xfeed);
		free(yfeed);
		free(zfeed);
	}
	if (NPoint) {
		free(xpoint);
		free(ypoint);
		free(zpoint);
	}
	if (nload) {
		free(dload);
		free(xload);
		free(yload);
		free(zload);
		free(cload);
		free(pload);
	}

	return 0;
}

#undef INPUT_FAIL
