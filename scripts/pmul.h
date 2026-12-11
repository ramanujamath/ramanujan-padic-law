static void PMUL(const CPLX *a, int da, const CPLX *b, int db, CPLX *c) {
    for (int i = 0; i <= da + db; i++) c[i] = 0;
    for (int i = 0; i <= da; i++) for (int j = 0; j <= db; j++) c[i + j] += a[i] * b[j];
}
