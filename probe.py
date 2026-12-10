import urllib.request, re, datetime as dt
def get(u):
    try:
        return urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "kmlb probe"}), timeout=60).read().decode("utf-8", "replace")
    except Exception as e:
        print("ERR", u, e); return ""
d = dt.datetime.utcnow().strftime("%Y%m%d")
idx = get(f"https://nomads.ncep.noaa.gov/pub/data/nccf/com/lmp/prod/lmp.{d}/")
names = sorted(set(re.findall(r'href="(lmp\.t\d{4}z\.lavtxt[^"]*)"', idx)))
print(names[-12:])
for kind in ("lavtxt.ascii", "lavtxt_ext.ascii"):
    last = [n for n in names if n.endswith(kind)][-1]
    b = get(f"https://nomads.ncep.noaa.gov/pub/data/nccf/com/lmp/prod/lmp.{d}/{last}")
    i = b.find(" KMLB ")
    print("=====", last, len(b))
    print(b[max(0, i - 5):i + 2600])
