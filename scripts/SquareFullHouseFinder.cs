using System;
using System.Collections;
using System.Collections.Concurrent;
using System.Collections.Generic;
using System.Threading.Tasks;
using UnityEngine;

// SquareFullHouseFinder: Full House (M6 with all 9 cells squares), square target sums only.
//
//   target sum S = 9*k*k  (a square that is also a multiple of 3)
//   centre e = c*c  (every centre, no 5% window)
//   leftover L = S - e = (3k - c)(3k + c)   <- easy to factor, so pairs come from primes
//
//   grid:   A1   top    A2
//           left  e     right
//           B2   bottom B1
//
// Only NEW types are listed: a copy that is just a smaller one times a square is skipped.

public class SquareFullHouseFinder : MonoBehaviour
{
    public long targetSum;
    public long counter;          // grids checked
    public long copiesFound;      // scaled copies of a type already found
    [SerializeField] private List<FullHouseResult> newTypes = new List<FullHouseResult>();

    private const long maxK = 100000;   // S goes up to 9 * maxK * maxK (about 9 * 10^10)
    private const int minPairs = 2;     // 2 pairs is the least a grid needs (old script used 4)

    private readonly HashSet<string> seen = new HashSet<string>();   // same grid found twice (turned or flipped)
    private readonly ConcurrentQueue<long[]> foundQueue = new ConcurrentQueue<long[]>();
    private readonly bool[] canBeSquareMod64 = new bool[64];
    private int[] smallestPrime;                                  // smallestPrime[n] for n up to 6*maxK
    private readonly Dictionary<long, (long x, long y)> primeAsTwoSquares = new Dictionary<long, (long x, long y)>();

    [Serializable]
    public class FullHouseResult
    {
        public string name;
        public long a, b, c, d, e, f, g, h, i;
    }

    public void Start()
    {
        Task.Run(() =>
        {
            try { RunTask(); }
            catch (Exception ex) { Debug.LogError("SquareFullHouseFinder stopped: " + ex); }
        });
        StartCoroutine(ProcessQueue());
    }

    private void RunTask()
    {
        // ---- runs once ----
        for (long n = 0; n < 64; n++) canBeSquareMod64[n * n % 64] = true;
        BuildPrimeTables(6 * maxK + 2);
        int halfCores = Math.Max(1, Environment.ProcessorCount / 2);

        // ---- main loop: one square target sum per step ----
        for (long k = 1; k <= maxK; k++)
        {
            long S = 9 * k * k;
            long threeK = 3 * k;
            targetSum = S;

            Parallel.For(1, threeK, new ParallelOptions { MaxDegreeOfParallelism = halfCores }, cLong =>
            {
                long c = cLong;
                long center = c * c;

                List<(long a, long b)> pairs = PairsFor(threeK - c, threeK + c);   // a + b = S - centre
                if (pairs.Count < minPairs) return;

                long checkedHere = 0;
                foreach (var p in pairs)
                {
                    // p in both directions on the main diagonal
                    for (int flip = 0; flip < 2; flip++)
                    {
                        long g0 = flip == 0 ? p.a : p.b;
                        long g8 = flip == 0 ? p.b : p.a;

                        foreach (var q in pairs)   // q one way only (the other way is the mirror image)
                        {
                            if (q.a == p.a) continue;
                            checkedHere++;

                            long g2 = q.a, g6 = q.b;
                            long g1 = S - g0 - g2;      if (!IsSquare(g1)) continue;
                            long g7 = S - g1 - center;  if (!IsSquare(g7)) continue;
                            long g3 = S - g0 - g6;      if (!IsSquare(g3)) continue;
                            long g5 = S - g3 - center;  if (!IsSquare(g5)) continue;

                            long[] grid = { g0, g1, g2, g3, center, g5, g6, g7, g8 };
                            if (HasDuplicates(grid)) continue;
                            foundQueue.Enqueue(grid);
                        }
                    }
                }
                System.Threading.Interlocked.Add(ref counter, checkedHere);
            });
        }
        Debug.Log("SquareFullHouseFinder finished at S = " + targetSum);
    }

    // ---- pairs: every way to write L = x*x + y*y, from the primes of L = m * n ----
    private List<(long a, long b)> PairsFor(long m, long n)
    {
        var pairs = new List<(long a, long b)>();

        // factor m and n with the smallest-prime table, add up the counts
        var factors = new Dictionary<long, int>();
        AddFactors(factors, m);
        AddFactors(factors, n);

        long scale = 1;
        var reps = new HashSet<(long u, long v)> { (1, 0) };
        foreach (var f in factors)
        {
            long p = f.Key; int count = f.Value;
            if (p % 4 == 3)
            {
                if (count % 2 == 1) return pairs;                 // odd power of a 3-mod-4 prime: no pairs at all
                for (int t = 0; t < count / 2; t++) scale *= p;
                continue;
            }
            var xy = p == 2 ? (1L, 1L) : primeAsTwoSquares[p];
            for (int t = 0; t < count; t++)
            {
                var next = new HashSet<(long u, long v)>();
                foreach (var rep in reps)
                {
                    long u = rep.u, v = rep.v;
                    AddRep(next, u * xy.Item1 - v * xy.Item2, u * xy.Item2 + v * xy.Item1);
                    AddRep(next, u * xy.Item1 + v * xy.Item2, u * xy.Item2 - v * xy.Item1);
                }
                reps = next;
            }
        }

        foreach (var rep in reps)
        {
            if (rep.v == 0 || rep.u == rep.v) continue;           // no 0 cells, no equal pair
            long x = rep.u * scale, y = rep.v * scale;
            pairs.Add((x * x, y * y));
        }
        return pairs;
    }

    private void AddFactors(Dictionary<long, int> factors, long x)
    {
        while (x > 1)
        {
            long p = smallestPrime[x];
            int count;
            factors.TryGetValue(p, out count);
            factors[p] = count + 1;
            x /= p;
        }
    }

    private static void AddRep(HashSet<(long u, long v)> reps, long s, long t)
    {
        if (s < 0) s = -s;
        if (t < 0) t = -t;
        if (s < t) { long tmp = s; s = t; t = tmp; }
        reps.Add((s, t));
    }

    // smallest prime of every number up to n, and x*x + y*y for every prime 1 mod 4
    private void BuildPrimeTables(long n)
    {
        smallestPrime = new int[n + 1];
        for (long i = 2; i <= n; i++)
        {
            if (smallestPrime[i] != 0) continue;
            smallestPrime[i] = (int)i;
            for (long j = i * i; j <= n; j += i) if (smallestPrime[j] == 0) smallestPrime[j] = (int)i;
            if (i % 4 == 1) primeAsTwoSquares[i] = Cornacchia(i);
        }
    }

    private static (long x, long y) Cornacchia(long p)
    {
        long z = 0;
        for (long g = 2; g < p; g++)
        {
            z = PowMod(g, (p - 1) / 4, p);
            if (z * z % p == p - 1) break;
        }
        long a = p, b = z;
        while (b * b > p) { long tmp = a % b; a = b; b = tmp; }
        return (b, IntegerSqrt(p - b * b));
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

    private bool IsSquare(long x)
    {
        if (x <= 0) return false;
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

    private static bool HasDuplicates(long[] grid)
    {
        for (int i = 0; i < 9; i++)
            for (int j = i + 1; j < 9; j++)
                if (grid[i] == grid[j]) return true;
        return false;
    }

    private static long Gcd(long a, long b)
    {
        while (b != 0) { long t = a % b; a = b; b = t; }
        return a;
    }

    private IEnumerator ProcessQueue()
    {
        long[] cells;
        while (true)
        {
            while (foundQueue.TryDequeue(out cells))
            {
                var sorted = (long[])cells.Clone();
                Array.Sort(sorted);
                if (!seen.Add(string.Join(",", sorted))) continue;

                // roots of the 9 cells; if they all share a factor it's a scaled copy
                long common = 0;
                foreach (long x in cells) common = Gcd(common, IntegerSqrt(x));
                if (common > 1) { copiesFound++; continue; }

                long S = cells[0] + cells[1] + cells[2];
                long other = cells[6] + cells[7] + cells[8];
                var r = new FullHouseResult
                {
                    name = $"NEW TYPE  TargetSum: {S} | Other sum: {other} | Roots: " + string.Join(", ", Array.ConvertAll(cells, IntegerSqrt)),
                    a = cells[0], b = cells[1], c = cells[2], d = cells[3], e = cells[4], f = cells[5], g = cells[6], h = cells[7], i = cells[8]
                };
                newTypes.Add(r);
                Debug.Log(r.name);
            }
            yield return null;
        }
    }
}
