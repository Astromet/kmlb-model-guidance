import urllib.request, json, re, datetime as dt
def get(u, n=600):
    try:
        r = urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "kmlb-model-guidance probe"}), timeout=40)
        b = r.read().decode("utf-8", "replace"); print(f"OK {r.status} {len(b)} {u}"); return b
    except Exception as e:
        print(f"ERR {u}: {e}"); return ""
now = dt.datetime.utcnow()
d = now.strftime("%Y%m%d")
for u in ["https://www.weather.gov/source/mdl/LAMP/",
          "https://www.weather.gov/source/mdl/",
          f"https://nomads.ncep.noaa.gov/pub/data/nccf/com/lmp/prod/lmp.{d}/",
          "https://nomads.ncep.noaa.gov/pub/data/nccf/com/lmp/prod/"]:
    b = get(u)
    names = sorted(set(re.findall(r'href="([^"?/][^"]*)"', b)))
    print("  ", names[:80])
b = get("https://www.weather.gov/mdl/mos_getbull")
print("  ", re.findall(r'<option[^>]*value="([^"]*)"[^>]*>([^<]*)', b)[:60])
# HRRR archive
LAT, LON = 28.1028, -80.6453
for m in ("ncep_hrrr_conus", "gfs_hrrr"):
    for start in ("2023-06-01", "2024-01-01", "2024-07-01", "2025-01-01", "2025-07-01", "2026-01-01", "2026-06-01", "2026-11-01"):
        end = (dt.date.fromisoformat(start) + dt.timedelta(days=2)).isoformat()
        b = get(f"https://previous-runs-api.open-meteo.com/v1/forecast?latitude={LAT}&longitude={LON}&models={m}"
                f"&hourly=temperature_2m,temperature_2m_previous_day1,temperature_2m_previous_day2,precipitation_previous_day1,wind_speed_10m_previous_day1"
                f"&start_date={start}&end_date={end}")
        if b:
            try:
                h = json.loads(b).get("hourly", {})
                print("  ", m, start, {k: sum(v is not None for v in vs) for k, vs in h.items() if k != "time"})
            except Exception as e:
                print("  parse", e, b[:200])
    for back in (3, 30, 90, 180, 300):
        t = (now - dt.timedelta(days=back)).replace(hour=0, minute=0, second=0, microsecond=0)
        b = get(f"https://single-runs-api.open-meteo.com/v1/forecast?latitude={LAT}&longitude={LON}&models={m}"
                f"&hourly=temperature_2m,precipitation,cloud_cover,wind_gusts_10m&run={t:%Y-%m-%dT%H:%M}&forecast_days=3")
        if b:
            h = json.loads(b).get("hourly", {})
            print("  ", m, "run", t, {k: sum(v is not None for v in vs) for k, vs in h.items() if k != "time"})
