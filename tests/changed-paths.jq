# The paths a pull request changes, from GitHub's list of its files. A renamed
# file counts under its old path too, as a deletion there would.
.[] | .filename, (.previous_filename // empty)
