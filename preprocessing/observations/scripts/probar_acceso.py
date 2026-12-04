"""Prueba acotada de adquisición y lectura. Credenciales solo desde .netrc.

Uso: python conveccion/scripts/probar_acceso.py --descargar
Sin --descargar inspecciona únicamente archivos ya disponibles.
No imprime credenciales, cookies ni query strings de autenticación.
"""
from __future__ import annotations
import argparse
import hashlib
import importlib.metadata
import json
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import urlsplit, urlunsplit

import h5py
import numpy as np
import requests
import xarray as xr
from bs4 import BeautifulSoup

BASE = Path(__file__).resolve().parents[1]
ROOT = BASE.parent
CONFIG = BASE / "config/fase01_acceso_v1.json"


def now():
    return datetime.now(timezone.utc).isoformat()


def clean_url(url):
    u = urlsplit(url)
    return urlunsplit((u.scheme, u.netloc, u.path.split(';jsessionid=')[0], "", ""))


def write_json(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2, default=str), encoding="utf-8")


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download(session, url, source, cfg, ledger):
    filename = Path(urlsplit(url).path).name
    dest = BASE / "data/raw" / source / filename
    dest.parent.mkdir(parents=True, exist_ok=True)
    entry = dict(source=source, requested_url=clean_url(url), file=str(dest.relative_to(BASE)), started=now())
    if dest.exists():
        actual_hash = sha(dest)
        expected_hashes = set()
        for record_path in (BASE / "logs").glob("acceso_*.json"):
            for record in json.loads(record_path.read_text(encoding="utf-8")).get("downloads", []):
                if record.get("file") == entry["file"] and record.get("sha256"):
                    expected_hashes.add(record["sha256"])
        if expected_hashes and actual_hash not in expected_hashes:
            entry.update(status="archivo local difiere de su huella registrada", transferred_bytes=0)
            ledger.append(entry)
            return None
        entry.update(status="archivo local reutilizado", bytes=dest.stat().st_size, sha256=actual_hash, transferred_bytes=0)
        ledger.append(entry)
        return dest
    part = dest.with_suffix(dest.suffix + ".part")
    total_previous = sum(e.get("transferred_bytes", 0) for e in ledger)
    cap = min(cfg["individual_file_cap_bytes"], cfg["transfer_cap_bytes"] - total_previous)
    if cap <= 0:
        entry["status"] = "límite acumulado alcanzado"
        ledger.append(entry)
        return None
    try:
        with session.get(url, stream=True, timeout=(15, cfg.get("read_timeout_seconds", 40))) as response:
            entry.update(http_status=response.status_code, final_url=clean_url(response.url),
                         redirects=[dict(status=r.status_code, url=clean_url(r.url)) for r in response.history],
                         content_type=response.headers.get("Content-Type"),
                         advertised_bytes=response.headers.get("Content-Length"))
            if response.status_code != 200:
                entry["status"] = "acceso denegado o error HTTP"
                ledger.append(entry)
                return None
            expected = int(response.headers.get("Content-Length", 0))
            if expected > cap:
                entry["status"] = "archivo excede límite previo a descarga"
                ledger.append(entry)
                return None
            count = 0
            with part.open("wb") as f:
                for chunk in response.iter_content(1 << 18):
                    if not chunk:
                        continue
                    count += len(chunk)
                    if count > cap:
                        raise ValueError("Límite de transferencia alcanzado")
                    f.write(chunk)
            entry["transferred_bytes"] = count
            with part.open("rb") as f:
                magic = f.read(8)
            if not (magic.startswith(b"\x89HDF") or magic.startswith(b"CDF")):
                entry["status"] = "respuesta no científica (posible login HTML)"
                part.unlink()
                ledger.append(entry)
                return None
            part.replace(dest)
            entry.update(status="descargado", bytes=count, sha256=sha(dest), completed=now())
    except requests.RequestException as exc:
        entry.update(status="fallo de red", error_type=type(exc).__name__)
        if part.exists():
            entry["transferred_bytes"] = part.stat().st_size
            part.unlink()
        ledger.append(entry)
        return None
    except ValueError as exc:
        entry.update(status=str(exc))
        if part.exists():
            entry["transferred_bytes"] = part.stat().st_size
            part.unlink()
        ledger.append(entry)
        return None
    ledger.append(entry)
    return dest


def claas_qc(path):
    with xr.open_dataset(path) as ds:
        fields = {}
        for name, v in ds.variables.items():
            attrs = {k: v.attrs[k] for k in ["long_name", "units", "standard_name", "flag_values", "flag_meanings", "grid_mapping", "perspective_point_height", "longitude_of_projection_origin", "semi_major_axis", "semi_minor_axis"] if k in v.attrs}
            row = dict(dimensions=list(v.dims), shape=list(v.shape), dtype=str(v.dtype), attributes=attrs,
                       fill_value=v.encoding.get("_FillValue"), scale_factor=v.encoding.get("scale_factor"), add_offset=v.encoding.get("add_offset"))
            if v.size and np.issubdtype(v.dtype, np.number):
                # Ejemplo pequeño para lectura; el control global vendrá con el recorte.
                sample = v
                for dim in v.dims:
                    sample = sample.isel({dim: slice(None, None, max(1, v.sizes[dim] // 80))})
                values = np.asarray(sample.values)
                finite = np.isfinite(values)
                row.update(sampled_count=values.size, sampled_valid=int(finite.sum()),
                           sampled_min=float(values[finite].min()) if finite.any() else None,
                           sampled_max=float(values[finite].max()) if finite.any() else None)
            fields[name] = row
        return dict(file=str(path.relative_to(BASE)), source="CLAAS-3 muestra oficial", dimensions=dict(ds.sizes),
                    global_attributes={k: v for k, v in ds.attrs.items() if not any(x in k.lower() for x in ["email", "contact"])},
                    variables=fields, interpretation="Lectura y metadatos. Muestra instantánea, no serie ni tendencia.")


def imerg_qc_and_crop(path, box):
    with h5py.File(path) as f:
        group = f["Grid"]
        lat = np.asarray(group["lat"][:])
        lon = np.asarray(group["lon"][:])
        ilat = np.flatnonzero((lat >= box["south"]) & (lat <= box["north"]))
        ilon = np.flatnonzero((lon >= box["west"]) & (lon <= box["east"]))
        if not len(ilat) or not len(ilon):
            raise ValueError("Caja sin coordenadas IMERG")
        variables, crop, checks = {}, {}, {}
        datasets = []
        group.visititems(lambda name, item: datasets.append((name, item)) if isinstance(item, h5py.Dataset) else None)
        for name, d in datasets:
            attrs = {k: (v.decode() if isinstance(v, bytes) else str(v)) for k, v in d.attrs.items() if k in ["units", "_FillValue", "DimensionNames", "CodeMissingValue", "long_name"]}
            variables[name] = dict(shape=list(d.shape), dtype=str(d.dtype), attrs=attrs)
            if d.ndim == 3 and d.shape[1:] == (len(lon), len(lat)):
                values = d[:, ilon[0]:ilon[-1]+1, ilat[0]:ilat[-1]+1].transpose(0, 2, 1)
                fill = d.attrs.get("_FillValue", None)
                if fill is None:
                    fill = d.attrs.get("CodeMissingValue", None)
                valid = np.isfinite(values)
                if fill is not None:
                    try:
                        fill_number = float(np.asarray(fill).ravel()[0])
                        valid &= values != fill_number
                    except (TypeError, ValueError):
                        pass
                checks[name] = dict(n=values.size, valid=int(valid.sum()),
                                    min=float(values[valid].min()) if valid.any() else None,
                                    max=float(values[valid].max()) if valid.any() else None)
                values = values.astype(np.float32)
                values[~valid] = np.nan
                crop[name.replace("/", "_")] = (("time", "latitude", "longitude"), values)
        time_units = group["time"].attrs["units"]
        if isinstance(time_units, bytes):
            time_units = time_units.decode()
        time_values = xr.coding.times.decode_cf_datetime(group["time"][:], time_units)
        ds = xr.Dataset(crop, coords=dict(time=time_values, latitude=lat[ilat], longitude=lon[ilon]))
        bounds = xr.coding.times.decode_cf_datetime(group["time_bnds"][:], time_units)
        ds["time_bnds"] = (("time", "nv"), bounds)
        ds.time.attrs["bounds"] = "time_bnds"
        ds.time.encoding.update(units=time_units, calendar="standard", dtype="float64")
        ds.time_bnds.encoding.update(units=time_units, calendar="standard", dtype="float64")
        ds.latitude.attrs.update(units="degrees_north", standard_name="latitude")
        ds.longitude.attrs.update(units="degrees_east", standard_name="longitude")
        ds.attrs.update(source_file=path.name, source_sha256=sha(path),
                        scope="Recorte técnico de una media hora, no serie ni tendencia",
                        source_time=cfg_time_from_file(path.name),
                        time_note="Tiempo físico decodificado desde Grid/time; comprobar intervalo mediante time_bnds original.")
        for name in crop:
            key = name.replace("Intermediate_", "Intermediate/")
            ds[name].attrs.update({k:v for k,v in variables[key]["attrs"].items() if k not in ["_FillValue", "CodeMissingValue"]})
        target = BASE / "data/processed/imerg" / path.with_suffix(".recorte.nc").name
        target.parent.mkdir(parents=True, exist_ok=True)
        ds.to_netcdf(target, encoding={k: {"zlib": True, "complevel": 4} for k in crop})
        return dict(file=str(path.relative_to(BASE)), source="IMERG Final V07", global_attributes={k: str(v) for k, v in f.attrs.items()},
                    variables=variables, subset_box=box, subset_dimensions=dict(ds.sizes), regional_value_checks=checks,
                    derived_file=str(target.relative_to(BASE)), derived_bytes=target.stat().st_size,
                    interpretation="Lectura y recorte. Una media hora no valida extremos ni continuidad.")


def cfg_time_from_file(name):
    # Mantener identificación inequívoca sin interpretar por ahora time_bnds HDF.
    return name.split("3IMERG.")[1].split(".0000")[0] if "3IMERG." in name else name


def run(fetch):
    cfg = json.loads(CONFIG.read_text(encoding="utf-8"))
    for folder in ["docs", "data/raw/claas", "data/raw/imerg", "data/processed/claas", "data/processed/imerg", "results/fase01_acceso", "logs", "manifests"]:
        (BASE / folder).mkdir(parents=True, exist_ok=True)
    session = requests.Session()
    session.headers["User-Agent"] = "Manuscrito8-conveccion-acceso/1.0"
    ledger, qc, failures = [], [], []
    if fetch:
        # Las tres adquisiciones son secuenciales y comparten el límite acumulado.
        for source in cfg["claas_samples"]:
            p = download(session, source["url"], "claas", cfg, ledger)
            if p:
                qc.append(claas_qc(p))
        query = dict(collection_concept_id=cfg["imerg"]["cmr_collection"],
                     temporal=cfg["imerg"]["sample_start"] + "," + cfg["imerg"]["sample_end"], page_size=1)
        r = session.get("https://cmr.earthdata.nasa.gov/search/granules.json", params=query, timeout=25)
        r.raise_for_status()
        meta = r.json()
        write_json(BASE / "docs/imerg_granule_sample.json", dict(query=query, accessed=now(), response=meta))
        entries = meta.get("feed", {}).get("entry", [])
        if entries:
            links = [x["href"] for x in entries[0].get("links", [])
                     if x.get("rel", "").endswith("/data#") and x.get("href", "").startswith("https://") and not x.get("inherited")]
            if links:
                p = download(session, links[0], "imerg", cfg, ledger)
                if p:
                    qc.append(imerg_qc_and_crop(p, cfg["box"]))
        # Solo inspeccionar la página de pedido. No crear cuentas ni enviar pedidos.
        r = session.get(cfg["historical_order"]["url"], timeout=25)
        soup = BeautifulSoup(r.text, "html.parser")
        write_json(BASE / "docs/claas_historical_access.json", dict(accessed=now(), http_status=r.status_code,
                   sign_in_visible=any("sign in" in a.get_text().lower() for a in soup.select("a")),
                   form_fields=[x.get("name") for x in soup.select("form input[name]")],
                   status="Página de pedido probada, pedido autenticado todavía no enviado"))
    else:
        for p in sorted((BASE / "data/raw/claas").glob("*.nc")):
            qc.append(claas_qc(p))
        for p in sorted((BASE / "data/raw/imerg").glob("*.HDF5")):
            qc.append(imerg_qc_and_crop(p, cfg["box"]))
    for item in ledger:
        if item["status"] not in ["descargado", "archivo local reutilizado"]:
            failures.append(item)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    write_json(BASE / f"logs/acceso_{stamp}.json", dict(config_sha256=sha(CONFIG), mode="descarga" if fetch else "local", downloads=ledger))
    write_json(BASE / "results/fase01_acceso/calidad_muestras.json", dict(checked=now(), samples=qc, access_failures=failures,
               limitation="Fase técnica. No valida clasificación, estabilidad entre satélites ni tendencias."))
    versions = {}
    for lib in ["requests", "xarray", "numpy", "netCDF4", "h5py", "beautifulsoup4", "pyproj"]:
        try:
            versions[lib] = importlib.metadata.version(lib)
        except importlib.metadata.PackageNotFoundError:
            versions[lib] = "no instalado"
    write_json(BASE / "config/environment_observed.json", dict(python=sys.version, platform=platform.platform(), packages=versions))
    print(json.dumps(dict(samples_read=len(qc), transferred_bytes=sum(x.get("transferred_bytes", 0) for x in ledger),
                         downloads=[dict(source=x["source"], status=x["status"], bytes=x.get("bytes"), http=x.get("http_status")) for x in ledger],
                         qc_files=[dict(file=x["file"], variables=list(x["variables"]), dims=x.get("subset_dimensions", x.get("dimensions"))) for x in qc]), ensure_ascii=False, indent=2))


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    parser = argparse.ArgumentParser()
    parser.add_argument("--descargar", action="store_true")
    run(parser.parse_args().descargar)
