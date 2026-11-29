package khi;

/** Open-addressing set of non-negative ints (linear probing, backward-shift deletion). */
final class IntSet {
    static final int EMPTY = -1;
    int[] keys;
    int size;

    IntSet(int cap) {
        keys = new int[cap];
        java.util.Arrays.fill(keys, EMPTY);
    }

    private static int hash(int k) {
        int h = k * 0x9E3779B1;
        return h ^ (h >>> 15);
    }

    boolean contains(int k) {
        int mask = keys.length - 1;
        int i = hash(k) & mask;
        while (true) {
            int kk = keys[i];
            if (kk == k) return true;
            if (kk == EMPTY) return false;
            i = (i + 1) & mask;
        }
    }

    boolean add(int k) {
        int mask = keys.length - 1;
        int i = hash(k) & mask;
        while (true) {
            int kk = keys[i];
            if (kk == k) return false;
            if (kk == EMPTY) break;
            i = (i + 1) & mask;
        }
        if ((size + 1) * 4 > keys.length * 3) {
            int[] ok = keys;
            keys = new int[ok.length * 2];
            java.util.Arrays.fill(keys, EMPTY);
            mask = keys.length - 1;
            for (int kk : ok) {
                if (kk == EMPTY) continue;
                int j = hash(kk) & mask;
                while (keys[j] != EMPTY) j = (j + 1) & mask;
                keys[j] = kk;
            }
            i = hash(k) & mask;
            while (keys[i] != EMPTY) i = (i + 1) & mask;
        }
        keys[i] = k;
        size++;
        return true;
    }

    boolean remove(int k) {
        int mask = keys.length - 1;
        int i = hash(k) & mask;
        while (true) {
            int kk = keys[i];
            if (kk == k) break;
            if (kk == EMPTY) return false;
            i = (i + 1) & mask;
        }
        int j = i;
        while (true) {
            j = (j + 1) & mask;
            int kk = keys[j];
            if (kk == EMPTY) break;
            int h = hash(kk) & mask;
            boolean move = (i <= j) ? (h <= i || h > j) : (h <= i && h > j);
            if (move) { keys[i] = kk; i = j; }
        }
        keys[i] = EMPTY;
        size--;
        return true;
    }

    int[] toArray() {
        int[] r = new int[size];
        int c = 0;
        for (int k : keys) if (k != EMPTY) r[c++] = k;
        return r;
    }
}
