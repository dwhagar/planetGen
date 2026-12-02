# planetgen/describe/text.py

"""A Document as plain text for a terminal, with no markup (docs/design/architecture/system-description.md, section 4)."""

from planetgen.describe.render import rating_lines, render_document, share_text


def _table(header, rows):
    """A table for a terminal: every column as wide as its widest cell, two spaces between columns, and a rule of dashes under the header."""
    rows = [tuple(row) for row in rows]
    widths = [max(len(str(line[column])) for line in [header] + rows) for column in range(len(header))]
    lines = ["  ".join(str(cell).ljust(width) for cell, width in zip(line, widths)).rstrip() for line in [header] + rows]
    lines.insert(1, "  ".join("-" * width for width in widths))
    return "\n".join(lines)


class Style:
    """How each piece of a Document looks as plain text, for the walk the plain-string renderers share (`render.render_document`)."""

    @staticmethod
    def heading(depth, section):
        """The section's title, underlined with `=` at depth 1 and with `-` at depth 2, and alone at any deeper one."""
        title = section["title"]
        if depth <= 2:
            return f"{title}\n{('=' if depth == 1 else '-') * len(title)}"
        return title

    @staticmethod
    def facts(section, block, rows):
        """A facts block as a table of two columns; `rows` are `(key, label, text)` as the walk gives them, and neither `section` nor `block` is read."""
        return _table(("Property", "Value"), [(label, value) for _key, label, value in rows])

    @staticmethod
    def composition(block):
        """A composition block: its summary as a sentence after its label, its parts as a table of shares; either or both."""
        lines = []
        if block["summary"]:
            lines.append(f"{block['label']}: {block['summary']}.")
        if block["parts"]:
            lines.append(_table(("Component", "Share"), [(part["name"].capitalize(), share_text(part)) for part in block["parts"]]))
        return "\n\n".join(lines)

    @staticmethod
    def ratings(block):
        """A ratings block: the overall line, then the table of the categories."""
        headline, rows = rating_lines(block, "text")
        return headline + "\n\n" + _table(("Category", "Rating", "Score", "Notes"), rows)

    @staticmethod
    def join(chunks):
        """The pieces one blank line apart, with one newline at the end."""
        return "\n\n".join(chunks) + "\n"


def render(document):
    """The Document as plain text."""
    return render_document(document, Style, "text")
