"""Embeddings of campaign names with a small multilingual model (no generative AI, spec 6.7)."""
from __future__ import annotations

import numpy as np

MODEL = "intfloat/multilingual-e5-small"
PREFIX = "query: "
DIM = 384
_model = None


def _load():
    global _model
    if _model is None:
        from sentence_transformers import SentenceTransformer
        _model = SentenceTransformer(MODEL, device="cpu")
    return _model


def embed_names(names: list[str]) -> np.ndarray:
    """Unit-length embeddings, one row per name: `intfloat/multilingual-e5-small` on CPU, each name
    prefixed with `"query: "` as the model expects. Returns float32 of shape (len(names), 384)."""
    if len(names) == 0:
        return np.zeros((0, DIM), dtype=np.float32)
    e = _load().encode([PREFIX + n for n in names], normalize_embeddings=True, batch_size=64,
                       show_progress_bar=False, convert_to_numpy=True)
    return e.astype(np.float32)
