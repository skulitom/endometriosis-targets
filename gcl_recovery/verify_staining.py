"""Optional independent decoder check. Requires rdata==1.1.0 and additional RAM."""

import hashlib

from .io import require, source
from .staining import V25_HASH


def main():
    import rdata

    tables = rdata.read_rda(source("hpa25.rda"))["hpa_histology_data"]
    require(tables["metadata"]["HPAversion"][0] == "25.1", "Different version")
    a = tables["normal_tissue"]
    d = a[a.tissue.isin(["Endometrium", "Ovary"])]
    sig = hashlib.sha256(
        d.to_csv(sep="\t", lineterminator="\n", index=False).encode()
    ).hexdigest()
    require(
        d.shape == (76086, 6) and sig == V25_HASH, "Values differ from the fast decoder"
    )
    print("Verified 76,086 uterine and ovarian rows.", sig)


if __name__ == "__main__":
    main()
