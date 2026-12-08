from pathlib import Path

from markdown_it import MarkdownIt


ROOT = Path(__file__).resolve().parents[1]
REPORT_DIR = ROOT / "results/wu_additional_analyses"
MARKDOWN = REPORT_DIR / "additional_analyses.md"
HTML = REPORT_DIR / "additional_analyses.html"

CSS = """
:root {
  --ink: #1f2937;
  --muted: #5b6573;
  --accent: #155eef;
  --panel: #f7f9fc;
  --border: #d8dee8;
}
body {
  max-width: 1100px;
  margin: 0 auto;
  padding: 32px 28px 64px;
  color: var(--ink);
  font: 16px/1.55 -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif;
}
h1, h2 { line-height: 1.25; }
h1 { font-size: 2.2rem; border-bottom: 3px solid var(--accent); padding-bottom: 12px; }
h2 { margin-top: 38px; border-bottom: 1px solid var(--border); padding-bottom: 8px; }
a { color: var(--accent); }
img { max-width: 100%; height: auto; border: 1px solid var(--border); border-radius: 4px; }
pre {
  overflow-x: auto;
  background: #111827;
  color: #f9fafb;
  padding: 16px;
  border-radius: 6px;
}
code { font-family: ui-monospace, SFMono-Regular, Menlo, monospace; }
p code, li code, td code {
  background: var(--panel);
  padding: 2px 5px;
  border-radius: 3px;
}
table {
  width: 100%;
  border-collapse: collapse;
  margin: 16px 0;
}
th, td {
  border: 1px solid var(--border);
  padding: 8px 10px;
  text-align: left;
  vertical-align: top;
}
th { background: var(--panel); }
blockquote {
  margin-left: 0;
  border-left: 4px solid var(--accent);
  padding: 4px 16px;
  background: var(--panel);
}
@media print {
  body { padding: 12mm; }
  pre { white-space: pre-wrap; }
}
"""


def main():
    md = MarkdownIt("commonmark", {"breaks": False, "html": True}).enable("table")
    body = md.render(MARKDOWN.read_text(encoding="utf-8"))
    html = f"""<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>Wu et al. Additional Analyses</title>
  <style>{CSS}</style>
</head>
<body>
{body}
</body>
</html>
"""
    HTML.write_text(html, encoding="utf-8")
    print(HTML)


if __name__ == "__main__":
    main()
