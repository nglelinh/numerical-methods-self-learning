# Numerical Methods Self-Learning (Tự học Phương pháp số)

Bilingual (Vietnamese / English) university-level self-learning course in Numerical Methods, built on Jekyll with MathJax and the unified academic course theme.

- **GitHub Pages:** `https://nglelinh.github.io/numerical-methods-self-learning/`
- **Cloudflare Pages:** `https://numerical-methods-self-learning.pages.dev/`

## Structure

- `contents/vi/chapter00/` – `contents/vi/chapter09/`: Vietnamese lessons (4 parts, 10 chapters)
- `contents/en/chapter00/` – `contents/en/chapter09/`: English lessons
- `_data/course_parts.yml`: Sidebar grouping into 4 parts
- `tools/check_latex.py`: LaTeX and Markdown validator (`python3 tools/check_latex.py --root . --quiet`)

## Local Preview & Validation

```bash
bundle exec jekyll serve --livereload
python3 tools/check_latex.py --root . --quiet
```
