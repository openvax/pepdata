"""Package version metadata for ``pepdata``."""

__version__ = "1.5.0"


def print_version():
    """Print the installed ``pepdata`` version prefixed with ``v``."""
    print(f"v{__version__}")


if __name__ == "__main__":
    print_version()
