# Contributing to `q2-faprotax`

Thank you for your interest in contributing to `q2-faprotax`! We welcome contributions from bioinformaticians, microbial ecologists, developers, and researchers.

---

## 🚀 How to Contribute

### 1. Reporting Bugs
- Search existing [GitHub Issues](https://github.com/LaBiOmicS/q2-faprotax/issues) to verify the bug hasn't been reported.
- Open a new issue using the **Bug Report** template.
- Include full CLI command invocations, QIIME 2 version, the FAPROTAX database used, and complete error tracebacks.

### 2. Suggesting Features
- Open an issue using the **Feature Request** template.
- Explain the use case. Changes to the functional groups themselves belong to FAPROTAX, not to this plugin.

### 3. Submitting Pull Requests (PRs)
1. Fork the repository and create a feature branch:
   ```bash
   git checkout -b feature/my-new-feature
   ```
2. Create an official QIIME 2 environment (2026.10 or the 2024.10 amplicon distribution) and install the package in editable mode (see the README, *Installation*):
   ```bash
   conda env update -n qiime2-2026.10 --file environment.yml
   conda activate qiime2-2026.10
   pip install -e . --no-deps
   qiime dev refresh-cache
   ```
3. Write clean, PEP 8 compliant code (`flake8`) and add unit tests under `q2_faprotax/tests/`. Tests should check numbers, not only output types.
4. Run unit tests locally using `pytest`:
   ```bash
   pytest
   ```
5. Commit your changes with informative commit messages and push to your fork.
6. Submit a Pull Request targeting the `main` branch.

---

## 📜 Code Style & Testing
- Code formatting follows PEP 8 standards (`flake8`, maximum line length 99).
- Ensure all public functions have descriptive docstrings.
- PRs will only be merged if all GitHub Actions CI checks pass.
- The default output must stay identical to the official FAPROTAX `collapse_table.py`. If you touch `_database.py`, compare the assignments with the official `read_groups` and `assign_records_to_groups` (FAPROTAX defaults) on the distinct labels of a real taxonomy, and report the result in the pull request.
- Do not edit `q2_faprotax/data/FAPROTAX.txt`. To ship a new FAPROTAX release, replace the file with the unmodified official one and update the version and checksum in `q2_faprotax/tests/test_database.py`.
- Record user-visible changes in `CHANGELOG.md`.

## License

Contributions are licensed under the project's [MIT License](LICENSE). The bundled FAPROTAX database keeps its own license.
