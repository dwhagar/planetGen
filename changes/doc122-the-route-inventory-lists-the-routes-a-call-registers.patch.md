**Headline:** The API route list in the docs now names the six edit routes (`DELETE /api/planets|moons|belts/<id>` and `POST .../<id>/regenerate`) that no decorator registers.

### Fixed
- DOC.122: `scripts/build_reference_inventory.py` found routes by reading the `@bp.route` decorators in the source, so the routes `edits._body_routes` registers by a call had no row in `docs/generated/api-routes.md`. It now reads the routes from a bare Flask app that holds the blueprints under `src/planetgen/api/` (the `uid` converter, no database, no settings), so a route registered any way is listed with its methods and its view's first docstring sentence. The page grows from 177 to 183 routes. `tests/test_doc122_route_inventory.py` holds the page to the real app's route table (every `/api` route has a row and every row is a route). The generated site copy under `docs/site/` is rebuilt by the TODO thread with the other global documents.

generation-affects: none
generation-output: unchanged
