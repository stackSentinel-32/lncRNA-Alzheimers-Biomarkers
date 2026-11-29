import pytest
from streamlit.testing.v1 import AppTest
from dashboard.loader import ROOT, KEYS, load

def test_allowlist():
    for key in KEYS:
        assert len(load(key))
    with pytest.raises(ValueError):
        load("../data/raw/GSE140829_series_matrix.txt.gz")

def test_pages():
    app=AppTest.from_file(str(ROOT/"app.py"),default_timeout=30).run()
    for page in app.sidebar.radio[0].options:
        app.sidebar.radio[0].set_value(page).run()
        assert not app.exception and not app.error, page
        if page=="Illustrative model":
            app.button[0].click().run()
            assert not app.exception and not app.error and app.metric

def test_missing_aggregate(tmp_path,monkeypatch):
    import dashboard.loader as loader
    monkeypatch.setattr(loader,"DATA",tmp_path)
    with pytest.raises(FileNotFoundError):
        loader.load("cohorts")
