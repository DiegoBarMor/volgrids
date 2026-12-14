#!/bin/bash
set -eu

echo
echo ">>> TEST SMIFFER 1: Benchmark, Pocket Sphere mode"

fapbs="testdata/smiffer/apbs"
fpdb="testdata/smiffer/pdb_clean"
fout="testdata/smiffer/pocket_sphere"
mkdir -p $fout

names=(1akx 1bg0 1eby 1ehe 1h7l 1i9v 1iqj 1ofz 2esj 3dd0 3ee4 4f8u 5bjo 5kx9 5m9w 6e9a 6tf3 7oax0 7oax1 8eyv)
for name in "${names[@]}"; do
    cp "$fpdb/$name.pdb" "$fout/$name.pdb"
done

python3 volgrids smiffer $fpdb/1akx.pdb  -o $fout -a $fapbs/1akx.pdb.mrc  -s  -2.677  -4.466   -0.020   9.698 --pack # rna
python3 volgrids smiffer $fpdb/1bg0.pdb  -o $fout -a $fapbs/1bg0.pdb.mrc  -s  21.078  12.898   40.207  11.895 --pack # prot
python3 volgrids smiffer $fpdb/1eby.pdb  -o $fout -a $fapbs/1eby.pdb.mrc  -s  13.128  22.854    5.661  10.310 --pack # prot
python3 volgrids smiffer $fpdb/1ehe.pdb  -o $fout -a $fapbs/1ehe.pdb.mrc  -s  50.266  11.982   20.951  11.555 --pack # prot
python3 volgrids smiffer $fpdb/1h7l.pdb  -o $fout -a $fapbs/1h7l.pdb.mrc  -s  18.424  16.846   35.302   8.523 --pack # prot
python3 volgrids smiffer $fpdb/1i9v.pdb  -o $fout -a $fapbs/1i9v.pdb.mrc  -s  22.853  -8.022   15.465  14.252 --pack # rna
python3 volgrids smiffer $fpdb/1iqj.pdb  -o $fout -a $fapbs/1iqj.pdb.mrc  -s   4.682  21.475    7.161  14.675 --pack # prot
python3 volgrids smiffer $fpdb/1ofz.pdb  -o $fout -a $fapbs/1ofz.pdb.mrc  -s  41.092  10.237   74.244   9.563 --pack # prot
python3 volgrids smiffer $fpdb/2esj.pdb  -o $fout -a $fapbs/2esj.pdb.mrc  -s  21.865  -6.397   16.946  15.708 --pack # rna
python3 volgrids smiffer $fpdb/3dd0.pdb  -o $fout -a $fapbs/3dd0.pdb.mrc  -s  -4.599   3.904   15.646   8.944 --pack # prot
python3 volgrids smiffer $fpdb/3ee4.pdb  -o $fout -a $fapbs/3ee4.pdb.mrc  -s  28.062  17.653   14.159  12.542 --pack # prot
python3 volgrids smiffer $fpdb/4f8u.pdb  -o $fout -a $fapbs/4f8u.pdb.mrc  -s -33.649   0.380   -8.224  12.889 --pack # rna
python3 volgrids smiffer $fpdb/5bjo.pdb  -o $fout -a $fapbs/5bjo.pdb.mrc  -s   3.924  10.347  -13.364   6.632 --pack # rna
python3 volgrids smiffer $fpdb/5kx9.pdb  -o $fout -a $fapbs/5kx9.pdb.mrc  -s  28.204  38.318   21.295  11.763 --pack # rna
python3 volgrids smiffer $fpdb/5m9w.pdb  -o $fout -a $fapbs/5m9w.pdb.mrc  -s  58.806  39.475    7.084  11.003 --pack # prot
python3 volgrids smiffer $fpdb/6e9a.pdb  -o $fout -a $fapbs/6e9a.pdb.mrc  -s  16.802  23.180   17.191  12.875 --pack # prot
python3 volgrids smiffer $fpdb/6tf3.pdb  -o $fout -a $fapbs/6tf3.pdb.mrc  -s  21.474  -9.821   18.388  11.750 --pack # rna
python3 volgrids smiffer $fpdb/7oax0.pdb -o $fout -a $fapbs/7oax0.pdb.mrc -s -16.980   7.444   -4.446  12.179 --pack # rna
python3 volgrids smiffer $fpdb/7oax1.pdb -o $fout -a $fapbs/7oax1.pdb.mrc -s  10.243  -5.151   -8.194  14.835 --pack # rna
python3 volgrids smiffer $fpdb/8eyv.pdb  -o $fout -a $fapbs/8eyv.pdb.mrc  -s  -1.612  -8.183   18.333  11.998 --pack # rna

# cp "$fpdb/2g5k.pdb" "$fout/"
# cp "$fpdb/2o3v.pdb" "$fout/"
# python3 volgrids smiffer $fpdb/2g5k.pdb -o $fout -s 3.476 27.8915 66.1055 15.0 -a $fapbs/2g5k.pdb.mrc # rna
# python3 volgrids smiffer $fpdb/2o3v.pdb -o $fout -s 0.478 -7.3925 45.962  15.0 -a $fapbs/2o3v.pdb.mrc # rna

### --chunks should give the same grids as the single-box run above
mkdir -p $fout/chunks
python3 volgrids smiffer $fpdb/1akx.pdb  -o $fout/chunks -a $fapbs/1akx.pdb.mrc  -s  -2.677  -4.466   -0.020   9.698 --pack --chunks 4
python3 volgrids vgtools compare $fout/1akx.all.cmap $fout/chunks/1akx.all.cmap -t 1e-6; echo

### same, with the slabs computed in parallel
mkdir -p $fout/chunks_mp
python3 volgrids smiffer $fpdb/1akx.pdb  -o $fout/chunks_mp -a $fapbs/1akx.pdb.mrc  -s  -2.677  -4.466   -0.020   9.698 --pack --chunks 7 -n 4
python3 volgrids vgtools compare $fout/1akx.all.cmap $fout/chunks_mp/1akx.all.cmap -t 1e-6; echo
