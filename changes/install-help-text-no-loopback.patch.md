**Headline:** The install script's Apache hint no longer spells out `http://localhost/api`, which a deploy-script test reads as a hard-coded API address.

### Changed
- **`install.sh`**: the hint for step 1 says "if the api_base_url in config.json names localhost" instead of "is http://localhost/api". `test_no_deploy_script_reaches_the_api_on_a_literal_loopback_address` (OPS.86) read that line of help text as a script asking the API on a loopback address and was red on main.

**Generation affects:**
- nothing (install help text only).
