# planetgen/describe/markdown.py

"""A Document as Markdown, on request (docs/design/architecture/system-description.md, section 4)."""

from planetgen.describe.render import rating_lines, render_document, share_text


def _cell(text):
    """A cell's text with every `|` escaped, so that it does not end the cell."""
    return text.replace("|", "\\|")


def _table(header, rows):
    """A pipe table: the header line, the rule under it and one line a row."""
    lines = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    lines += ["| " + " | ".join(_cell(cell) for cell in row) + " |" for row in rows]
    return "\n".join(lines)


class Style:
    """How each piece of a Document looks in Markdown, for the walk the plain-string renderers share (`render.render_document`)."""

    @staticmethod
    def heading(depth, section):
        """The section's title after `depth` number signs."""
        return f"{'#' * depth} {section['title']}"

    @staticmethod
    def facts(section, block, rows):
        """A facts block as a table of two columns; `rows` are `(key, label, text)` as the walk gives them, and neither `section` nor `block` is read."""
        return _table(["Property", "Value"], [(label, value) for _key, label, value in rows])

    @staticmethod
    def composition(block):
        """A composition block: its summary as a sentence after its label in bold, its parts as a table of shares; either or both."""
        lines = []
        if block["summary"]:
            lines.append(f"**{block['label']}**: {block['summary']}.")
        if block["parts"]:
            lines.append(_table(["Component", "Share"], [(part["name"].capitalize(), share_text(part)) for part in block["parts"]]))
        return "\n\n".join(lines)

    @staticmethod
    def ratings(block):
        """A ratings block: the overall line, then the table of the categories."""
        headline, rows = rating_lines(block, "markdown")
        return headline + "\n\n" + _table(["Category", "Rating", "Score", "Notes"], rows)

    @staticmethod
    def join(chunks):
        """The pieces one blank line apart, with one newline at the end."""
        return "\n\n".join(chunks) + "\n"


def render(document):
    """The Document as Markdown."""
    return render_document(document, Style, "markdown")
