# Windows environment

Tested interpreter: 3.12.10. Installed core versions: numpy 2.5.4, pandas 3.1.0, scipy 1.18.1, scikit-learn 1.9.1, streamlit 1.67.0, shap 0.54.1, pydeseq2 0.6.0, pytest 9.2.0.

Use a separate virtual environment for a fresh installation. The research requirements contain minimum versions; use the frozen manifest for exact estimator-compatible versions. C++ annotation requires g++.

~~~powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt -r dashboard/requirements.txt
.\.venv\Scripts\python.exe -m streamlit run app.py
~~~

The dashboard reads compact, fixed aggregate tables. Raw datasets are unnecessary. For a lightweight explorer install only dashboard/requirements.txt; optional serialized-model inference also requires the recorded scientific stack.
