"""Rebuild and verify every circuit of the 4x4..1024x1024 comparison (about two minutes).
Run: python compare.py   (needs only parity_schedules.py beside it, Python 3.10+)
Batch sizes were chosen by a sweep: every w>=2 / every l<=m/2 up to m=128, coarser steps above.
"""
import parity_schedules as ps
# kind, m, batch size, expected depth, expected CX count
ROWS = [
    ('direct', 4, None, 8, 32),
    ('cyclic', 4, None, 13, 32),
    ('batching', 4, 2, 38, 62),
    ('batching', 4, 2, 38, 62),
    ('batching_merged', 4, 2, 34, 56),
    ('moving', 4, 2, 21, 37),
    ('direct', 8, None, 16, 128),
    ('cyclic', 8, None, 19, 98),
    ('batching', 8, 3, 97, 255),
    ('batching', 8, 2, 80, 232),
    ('batching_merged', 8, 2, 74, 218),
    ('moving', 8, 4, 35, 118),
    ('direct', 16, None, 32, 512),
    ('cyclic', 16, None, 31, 328),
    ('batching', 16, 4, 184, 840),
    ('batching', 16, 3, 164, 820),
    ('batching_merged', 16, 3, 140, 730),
    ('moving', 16, 8, 53, 380),
    ('direct', 32, None, 64, 2048),
    ('cyclic', 32, None, 51, 1174),
    ('batching', 32, 6, 366, 2982),
    ('batching', 32, 4, 316, 2828),
    ('batching_merged', 32, 4, 266, 2518),
    ('moving', 32, 16, 85, 1290),
    ('direct', 64, None, 128, 8192),
    ('cyclic', 64, None, 87, 4404),
    ('batching', 64, 8, 612, 9580),
    ('batching', 64, 5, 571, 9777),
    ('batching_merged', 64, 7, 452, 8126),
    ('moving', 64, 32, 141, 4648),
    ('direct', 128, None, 256, 32768),
    ('cyclic', 128, None, 155, 17010),
    ('batching', 128, 12, 1085, 32953),
    ('batching', 128, 8, 980, 32468),
    ('batching_merged', 128, 10, 781, 28081),
    ('moving', 128, 43, 243, 17762),
    ('direct', 256, None, 512, 131072),
    ('cyclic', 256, None, 287, 66800),
    ('batching', 256, 16, 1772, 112276),
    ('batching', 256, 10, 1674, 114182),
    ('batching_merged', 256, 15, 1304, 98250),
    ('moving', 256, 65, 420, 68828),
    ('direct', 512, None, 1024, 524288),
    ('cyclic', 512, None, 547, 264686),
    ('batching', 512, 23, 2989, 398891),
    ('batching', 512, 14, 2795, 402163),
    ('batching_merged', 512, 22, 2210, 355942),
    ('moving', 512, 105, 747, 269782),
    ('direct', 1024, None, 2048, 2097152),
    ('cyclic', 1024, None, 1063, 1053676),
    ('batching', 1024, 32, 4876, 1432740),
    ('batching', 1024, 18, 4675, 1459901),
    ('batching_merged', 1024, 26, 3704, 1330438),
    ('moving', 1024, 129, 1360, 1070024),
]
BUILD = {"direct": lambda m,p: ps.direct(m), "cyclic": lambda m,p: ps.cyclic(m),
         "batching": ps.batching, "batching_merged": ps.batching_merged, "moving": ps.moving}
for kind, m, p, depth, cx in ROWS:
    n = 2*m + (kind == "cyclic"); g = BUILD[kind](m, p)
    assert ps.verify(g, m, n) == (True, True)
    assert (ps.depth(g, n), len(g)) == (depth, cx)
    print(kind, m, p, "depth", depth, "cx", cx, "verified")
