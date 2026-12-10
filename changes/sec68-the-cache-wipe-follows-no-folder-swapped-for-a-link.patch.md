**Headline:** The update's cache wipe no longer removes files outside the caches when the web server's user swaps a folder for a link.

### Security
- SEC.68 (bug): every update wipes the map's node cache and the band tables as root (`planetgen clear_caches`), and both folders belong to the web server's user. The wipe listed each folder and then removed every file by its path, looked up again at each removal, so a folder inside that the web user swapped for a link once it was listed had root remove, in whatever folder the link named, every file whose name the web user had put in its own folder: the galaxy database's files, `/etc/shadow` or the code, at an update the web user can start itself with the Update button (a probe with 20,000 files: root removed 18,342 of its own through the link). Now the wipe walks with `os.fwalk`, which opens each folder once and checks it is the folder it listed, and measures and removes every name through that folder's descriptor, as `shutil.rmtree` does; a link inside is still removed as a link. New test in `tests/test_clear_caches.py`: a folder swapped for a link at the first removal, in each of the two caches, leaves the files of the folder the link names in place.

generation-affects: none
generation-output: unchanged
