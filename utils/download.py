"""Get the dataset from Zenodo with datahugger, unless it is already there."""
import shutil
import zipfile
from pathlib import Path

from utils.paths import DATA, EXPORT1, EXPORT2, ROOT


def have_data():
    return all((e / "data.h5").exists() for e in (EXPORT1, EXPORT2))


def unpack(archive, target=DATA):
    """Unpack the dataset's zip into `target`, whether or not the files sit inside a top-level folder."""
    tmp = ROOT / ".unpack"
    shutil.rmtree(tmp, ignore_errors=True)
    with zipfile.ZipFile(archive) as z:
        z.extractall(tmp)
    top = next(tmp.rglob(EXPORT1.name)).parent
    target.mkdir(exist_ok=True)
    for p in top.iterdir():
        dst = target / p.name
        if dst.is_dir():
            shutil.rmtree(dst)
        shutil.move(p, dst)
    shutil.rmtree(tmp)


def get_data(doi, download_dir=ROOT / "download"):
    """Download the record `doi` into `download_dir` and unpack it into data/."""
    if have_data():
        print("data/ is complete, nothing to download")
        return
    if "X" in doi:
        raise ValueError(f"{doi} is a placeholder: set the DOI of the Zenodo record, or put the dataset into {DATA}")
    import datahugger
    # unzip=False: datahugger would drop the folders inside a single zip file
    datahugger.get(doi, str(download_dir), unzip=False)
    for z in sorted(Path(download_dir).rglob("*.zip")):
        unpack(z)
    if not have_data():
        raise FileNotFoundError(f"the record {doi} does not contain the two campaigns")
    print("data/ is ready")
