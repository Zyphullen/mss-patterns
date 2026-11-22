using System;
using System.Collections;
using System.Collections.Concurrent;
using System.Collections.Generic;
using System.Threading.Tasks;
using UnityEngine;

// PrimePairsFast: same idea as TwoLayer, slimmed down.
//
//   centre e = C*C      targetSum S = 3*e      pairs: A + B = 2*e
//
//   grid:   Ai   top    Aj
//           left  e     right
//           Bj   bottom Bi
//
// All 8 lines always add to S, so we only count how many cells are squares.

public class PrimePairsFast : MonoBehaviour
{
    public long targetSum;
    public long counter;
    [SerializeField] private List<MagicSquareResult> magicSquares = new List<MagicSquareResult>();

    private const long startSum = 1;              // e.g. 1000000000000000000 to start at 10^18
    private const long maxC = 1518500249;         // biggest C where 4*C*C still fits in a long (S about 6.9 * 10^18)

    private readonly ConcurrentQueue<long[]> foundQueue = new ConcurrentQueue<long[]>();
    private readonly bool[] canBeSquareMod64 = new bool[64];
    private readonly Dictionary<long, (long x, long y)> primeSquareCache = new Dictionary<long, (long x, long y)>();
    private List<long> primes;

    [Serializable]
    public class MagicSquareResult
    {
        public string name;
        public long a, b, c, d, e, f, g, h, i;
    }

    public void Start()
    {
        Task.Run(() =>
        {
            try { RunTask(); }
            catch (Exception ex) { Debug.LogError("PrimePairsFast stopped: " + ex); }
        });
        StartCoroutine(ProcessQueue());
    }

    private void RunTask()
    {
        // ---- runs once ----
        for (long n = 0; n < 64; n++) canBeSquareMod64[n * n % 64] = true;
        primes = PrimesUpTo(IntegerSqrt(maxC) + 1);

        long C = IntegerSqrt(startSum / 3);
        if (C < 1) C = 1;

        // ---- main loop: one square centre per step ----
        for (; C <= maxC; C++)
        {
            long center = C * C;
            long twoCenter = center + center;
            targetSum = twoCenter + center;

            List<long> bigs = BigSidesOfPairs(C);   // the bigger square A of each pair, biggest first
            if (bigs.Count < 4) continue;           // same as TwoLayer: need at least 4 pairs

            long checkedHere = 0;

            for (int i = 0; i < bigs.Count; i++)
            {
                long Ai = bigs[i];
                long Bi = twoCenter - Ai;

                for (int j = i + 1; j < bigs.Count; j++)
                {
                    long Aj = bigs[j];

                    if (Ai - Aj >= center) break;          // left edge would be 0 or less, and only gets worse
                    if (Ai + Aj >= targetSum) continue;    // top edge would be 0 or less

                    checkedHere++;
                    long Bj = twoCenter - Aj;

                    long top    = targetSum - Ai - Aj;
                    long left   = targetSum - Ai - Bj;
                    long right  = targetSum - Aj - Bi;
                    long bottom = targetSum - Bi - Bj;

                    // 5 cells are already squares, so we need at least 2 square edges (7 of 9)
                    int misses = 0;
                    if (!IsSquare(top))   misses++;
                    if (!IsSquare(left))  misses++;
                    if (!IsSquare(right)) misses++;
                    if (misses == 3) continue;
                    if (!IsSquare(bottom)) misses++;
                    if (misses > 2) continue;

                    long[] grid = { Ai, top, Aj, left, center, right, Bj, bottom, Bi };
                    if (HasDuplicates(grid)) continue;

                    foundQueue.Enqueue(grid);
                }
            }

            counter += checkedHere;
        }
    }

    // Fast square test: most non-squares fail the mod-64 check without a square root.
    private bool IsSquare(long x)
    {
        if (!canBeSquareMod64[x & 63]) return false;
        long r = IntegerSqrt(x);
        return r * r == x;
    }

    private static long IntegerSqrt(long x)
    {
        if (x < 2) return x < 0 ? 0 : x;
        long r = (long)Math.Sqrt(x);
        while (r * r > x) r--;
        while ((r + 1) * (r + 1) <= x) r++;
        return r;
    }

    // ---- pair builder (runs once per centre, not in the inner loop) ----
    // Every way to write C*C = u*u + v*v gives a pair (u+v)^2 + (u-v)^2 = 2*C*C.
    private List<long> BigSidesOfPairs(long C)
    {
        var bigs = new List<long>();

        // factor C using the prime list
        var factors = new List<(long p, int count)>();
        long rest = C;
        foreach (long p in primes)
        {
            if (p * p > rest) break;
            if (rest % p != 0) continue;
            int count = 0;
            while (rest % p == 0) { rest /= p; count++; }
            factors.Add((p, count));
        }
        if (rest > 1) factors.Add((rest, 1));

        // quick count: number of pairs = (product of (2*count+1) over primes 1 mod 4 - 1) / 2
        long ways = 1;
        foreach (var f in factors) if (f.p % 4 == 1) ways *= 2 * f.count + 1;
        if ((ways - 1) / 2 < 4) return bigs;

        // build every (u, v) with u*u + v*v = C*C
        long scale = 1;
        var reps = new HashSet<(long u, long v)> { (1, 0) };
        foreach (var f in factors)
        {
            if (f.p % 4 != 1)
            {
                for (int k = 0; k < f.count; k++) scale *= f.p;   // 2 and primes 3 mod 4 just scale
                continue;
            }
            var xy = PrimeAsTwoSquares(f.p);
            long x = xy.x, y = xy.y;
            for (int k = 0; k < 2 * f.count; k++)
            {
                var next = new HashSet<(long u, long v)>();
                foreach (var rep in reps)
                {
                    long u = rep.u, v = rep.v;
                    AddRep(next, u * x - v * y, u * y + v * x);
                    AddRep(next, u * x + v * y, u * y - v * x);
                }
                reps = next;
            }
        }

        foreach (var rep in reps)
        {
            if (rep.v == 0) continue;             // that one is just (C*C, C*C)
            long s = (rep.u + rep.v) * scale;
            bigs.Add(s * s);
        }
        bigs.Sort((p, q) => q.CompareTo(p));      // biggest first
        return bigs;
    }

    private static void AddRep(HashSet<(long u, long v)> reps, long s, long t)
    {
        if (s < 0) s = -s;
        if (t < 0) t = -t;
        if (s < t) { long tmp = s; s = t; t = tmp; }
        reps.Add((s, t));
    }

    // p = x*x + y*y for a prime p that is 1 mod 4 (Cornacchia), saved so each prime is done once
    private (long x, long y) PrimeAsTwoSquares(long p)
    {
        if (primeSquareCache.TryGetValue(p, out var known)) return known;

        long z = 0;
        for (long g = 2; g < p; g++)
        {
            z = PowMod(g, (p - 1) / 4, p);
            if (z * z % p == p - 1) break;
        }
        long a = p, b = z;
        while (b * b > p) { long tmp = a % b; a = b; b = tmp; }
        var result = (b, IntegerSqrt(p - b * b));
        primeSquareCache[p] = result;
        return result;
    }

    private static long PowMod(long b, long e, long m)
    {
        long r = 1;
        b %= m;
        while (e > 0)
        {
            if ((e & 1) != 0) r = r * b % m;
            b = b * b % m;
            e >>= 1;
        }
        return r;
    }

    private static List<long> PrimesUpTo(long n)
    {
        var isComposite = new bool[n + 1];
        var list = new List<long>();
        for (long i = 2; i <= n; i++)
        {
            if (isComposite[i]) continue;
            list.Add(i);
            for (long k = i * i; k <= n; k += i) isComposite[k] = true;
        }
        return list;
    }

    private static bool HasDuplicates(long[] grid)
    {
        for (int i = 0; i < 9; i++)
            for (int j = i + 1; j < 9; j++)
                if (grid[i] == grid[j]) return true;
        return false;
    }

    private IEnumerator ProcessQueue()
    {
        long[] cells;
        while (true)
        {
            while (foundQueue.TryDequeue(out cells))
            {
                int squares = 0;
                foreach (long x in cells) if (IsSquare(x)) squares++;

                var r = new MagicSquareResult
                {
                    name = $"TargetSum: {cells[0] + cells[1] + cells[2]} | Squares: {squares}",
                    a = cells[0], b = cells[1], c = cells[2], d = cells[3], e = cells[4], f = cells[5], g = cells[6], h = cells[7], i = cells[8]
                };
                magicSquares.Add(r);
                Debug.Log(r.name + " | Grid: [" + string.Join(", ", cells) + "]");
            }
            yield return null;
        }
    }
}
