using System;
using System.IO;
using System.Collections.Generic;
using System.Linq;

// Each row is indexed by the five-set supporting the bracket with the fifth coordinate.
// Antisymmetrize that bracket by its first-five permutation sign; four-brackets have
// their usual order. Input determinant tables are exact signed four-by-four minors.
public class B9TraceInterpolation {
    static List<int[]> orders = new List<int[]>();
    static List<int> signs = new List<int>();
    static void MakeOrders(List<int> prefix, int sign) {
        if (prefix.Count == 5) { orders.Add(prefix.ToArray()); signs.Add(sign); return; }
        for (int i = 0; i < 5; i++) {
            if (prefix.Contains(i)) continue;
            int inversions=prefix.Count(j => j>i);
            prefix.Add(i);
            MakeOrders(prefix,inversions%2==0 ? sign : -sign);
            prefix.RemoveAt(prefix.Count-1);
        }
    }
    static int Quad(int[] v, int[] e) { return ((v[e[0]]*10+v[e[1]])*10+v[e[2]])*10+v[e[3]]; }
    static int[] Bits(int mask) { return Enumerable.Range(0,10).Where(i => (mask&(1<<i))!=0).ToArray(); }
    static long[] Measure(int[] d, int[][] g) {
        long[] val=new long[10];
        int[] perm=new int[10];
        checked {
        for (int mask=0;mask<1024;mask++) {
            int[] a=Bits(mask);
            if (a.Length!=5)continue;
            int[] b=Bits(1023^mask);
            long outer=0;
            for (int i=0;i<120;i++) {
                int[] left=orders[i];
                for (int k=0;k<5;k++)perm[k]=a[left[k]];
                long inner=0;
                foreach (int[] right in orders) {
                    for (int k=0;k<5;k++)perm[k+5]=b[right[k]];
                    long z=d[Quad(perm,g[0])];
                    for (int u=1;u<5 && z!=0;u++)z*=d[Quad(perm,g[u])];
                    inner+=z;
                }
                outer+=signs[i]*inner;
            }
            for (int i=0;i<5;i++) {
                int[] sub=a.Where((v,j)=>j!=i).ToArray();
                long minor=d[((sub[0]*10+sub[1])*10+sub[2])*10+sub[3]];
                val[a[i]]+=(i%2==0?1:-1)*outer*minor;
            }
        }
        }
        return val;
    }
    public static void Main(string[] args) {
        MakeOrders(new List<int>(),1);
        int[][] tables=File.ReadAllLines(args[0]).Select(x=>x.Split(' ').Select(int.Parse).ToArray()).ToArray();
        foreach (string row in File.ReadLines(args[1])) {
            int[] flat=row.Split(' ').Select(int.Parse).ToArray();
            int[][] graph=Enumerable.Range(0,5).Select(j=>flat.Skip(4*j).Take(4).ToArray()).ToArray();
            List<long> r=new List<long>();
            foreach(int[] table in tables)r.AddRange(Measure(table,graph));
            Console.WriteLine(string.Join(" ",r)); Console.Out.Flush();
        }
    }
}
