package khi;

/** Open-addressing map from int keys to M long values per key (linear probing, backward-shift deletion). */
final class Row {
    static final int EMPTY = -1;
    int[] keys;
    long[] vals;
    int size;

    Row(int cap, int M) {
        keys = new int[cap];
        java.util.Arrays.fill(keys, EMPTY);
        vals = new long[cap * M];
    }

    private static int hash(int k) {
        int h = k * 0x9E3779B1;
        return h ^ (h >>> 15);
    }

    /** slot of key k, or -1 */
    int find(int k) {
        int mask = keys.length - 1;
        int i = hash(k) & mask;
        while (true) {
            int kk = keys[i];
            if (kk == k) return i;
            if (kk == EMPTY) return -1;
            i = (i + 1) & mask;
        }
    }

    /** slot of key k; inserts it with zero values if absent. The returned slot is valid until the next insert. */
    int findOrInsert(int k, int M) {
        int mask = keys.length - 1;
        int i = hash(k) & mask;
        while (true) {
            int kk = keys[i];
            if (kk == k) return i;
            if (kk == EMPTY) break;
            i = (i + 1) & mask;
        }
        if ((size + 1) * 4 > keys.length * 3) {
            grow(M);
            mask = keys.length - 1;
            i = hash(k) & mask;
            while (keys[i] != EMPTY) i = (i + 1) & mask;
        }
        keys[i] = k;
        for (int m = 0; m < M; m++) vals[i * M + m] = 0;
        size++;
        return i;
    }

    private void grow(int M) {
        int[] ok = keys;
        long[] ov = vals;
        int cap = ok.length * 2;
        keys = new int[cap];
        java.util.Arrays.fill(keys, EMPTY);
        vals = new long[cap * M];
        int mask = cap - 1;
        for (int j = 0; j < ok.length; j++) {
            int k = ok[j];
            if (k == EMPTY) continue;
            int i = hash(k) & mask;
            while (keys[i] != EMPTY) i = (i + 1) & mask;
            keys[i] = k;
            System.arraycopy(ov, j * M, vals, i * M, M);
        }
    }

    /** removes the key in the given slot */
    void removeSlot(int i, int M) {
        int mask = keys.length - 1;
        int j = i;
        while (true) {
            j = (j + 1) & mask;
            int k = keys[j];
            if (k == EMPTY) break;
            int h = hash(k) & mask;
            boolean move = (i <= j) ? (h <= i || h > j) : (h <= i && h > j);
            if (move) {
                keys[i] = k;
                System.arraycopy(vals, j * M, vals, i * M, M);
                i = j;
            }
        }
        keys[i] = EMPTY;
        size--;
    }

    boolean remove(int k, int M) {
        int i = find(k);
        if (i < 0) return false;
        removeSlot(i, M);
        return true;
    }
}
