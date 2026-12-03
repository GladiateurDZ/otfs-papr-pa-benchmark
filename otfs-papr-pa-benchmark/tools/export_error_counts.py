"""Export per-point error counts, frames and BER of the BER-versus-IBO result files to CSV.
Usage: python export_error_counts.py <file.mat> [<file.mat> ...] > error_counts.csv"""
import sys
import scipy.io as sio
print("file,detector,case,IBO_dB,frames,bits,errors,BER")
for f in sys.argv[1:]:
    o = sio.loadmat(f, squeeze_me=True, struct_as_record=False)["out"]
    cfg = sio.loadmat(f, squeeze_me=True, struct_as_record=False)["cfg"]
    nb = int(cfg.Nb)
    for d, det in enumerate(["MRC", "Block-LMMSE"]):
        for c, name in enumerate(o.names):
            for i, ibo in enumerate(o.ibos):
                n = int(o.frames[i]); e = int(o.err[d, c, i])
                print(f"{f.split('/')[-1]},{det},\"{name}\",{ibo},{n},{n*nb},{e},{e/(n*nb):.4e}")
