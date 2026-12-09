from pysam.libchtslib import hts_features_dict as _hts_features_dict

features = _hts_features_dict()

_legacy = {
    "HTSLIB": ...,
    "ENABLE_GCS": "GCS",
    "ENABLE_PLUGINS": "plugins",
    "ENABLE_S3": "S3",
    "HAVE_COMMONCRYPTO": 1,
    "HAVE_HMAC": 1,
    "HAVE_LIBBZ2": "bzip2",
    "HAVE_LIBCURL": "libcurl",
    "HAVE_LIBDEFLATE": "libdeflate",
    "HAVE_LIBLZMA": "lzma",
    "HAVE_MMAP": 1,
}


def __getattr__(legacy_name):
    if value := _legacy.get(legacy_name):
        if isinstance(value, str): return 1 if features[value] else 0
        elif isinstance(value, int): return value
        elif legacy_name == "HTSLIB": return "builtin" if features["htslib"] != "external" else "None"
        else: return 0
    else:
        raise AttributeError(f"module {__name__!r} has no attribute {legacy_name!r}")


def __dir__():
    return ("features", *_legacy.keys())
