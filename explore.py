"""用 Pt1 的真实文件定位 P1003，找出共用网格位置的其他电图。"""
from starter import build

d = build()
i = d["points"][1003]
print(i, d["xyz"][i], d["values"][i])
print([k for k, v in d["points"].items() if v == i])
