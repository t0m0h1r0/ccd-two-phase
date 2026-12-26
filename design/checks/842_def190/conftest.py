def pytest_addoption(parser):
    parser.addoption("--ref-run", default=None, help="比べる元の走り（theoremA・格子 24 の s_000.npz・s_001.npz が在る所）")
    parser.addoption("--ref-code", default=None, help="元の読み手の所（既定はこのリポジトリの crest/step）")
