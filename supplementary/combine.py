"""Rebuild the combined supplement from the verified individual ZIPs. Python 3.10+."""
from pathlib import Path
import hashlib
import zipfile
import urllib.request
import argparse
import shutil
import tempfile

root = Path(__file__).resolve().parent
output = root / 'HCC_KPNA2_S1-S12.zip'
expected = '23ef29f5acaa8de3cbb4f5b4d20654977d1d64a93eb4041d7c424775c6978a56'
def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as source:
        for block in iter(lambda: source.read(1048576), b''):
            h.update(block)
    return h.hexdigest()

# Source paths and SHA-256 checksums are fixed to this supplement edition.
files = {'S01_Cohorts.zip': 'a41d614c00f8e7a0a483ee33d48ae9b1ac0f810ce92c3ce71a5fe30213081b4e', 'S02_GEO.zip': '35f7ac96cdd4990fbef0a1b62429f2d3eb8a6525f71a662ef83859e863dcb453', 'S03_Meta_analysis.zip': '0710fb7b06d4f08c824ea3f4be8792b0996f6ba4654e58e7a1f240482cb5ca5c', 'S04_Multiomics.zip': '2769ccee5fc939bdbca3372a51eb90142f4f34aae748e57f145b10cab68a1d67', 'S05_TCGA_survival.zip': '5294f6a6d3679417ed4af405d61559ea21e07e9a7e1b53577b10bde870ccde92', 'S06_External_survival.zip': 'c3e68be7baaaa49e668bb4861900fc7119c7f95c88e2f0b48e068df0a8088d43', 'S07_Networks.zip': '46ba6ecb34e62cdcd97f831d76d38e35d41b8fcfd7b9c9bdf3eaea52e6a732d4', 'S08_Enrichment.zip': 'b54f33d988da222b4313529e7871a07974e74845a84dced3aa500de3e024cbf2', 'S09_Immune_scores.zip': '5cfcf1ff0d0e157067d4453bb15b7aec23925dde84a2c649aa2d46c8b81914b4', 'S10_CIBERSORT.zip': '5577fb7df243b2dc172ba181fb001f8863c53abf325ad34006831975c850f346', 'S11_Docking.zip': '56c2401d2ff3a47083ba27ab4ab22afa9a2789c7fd45e9380821a8941ecda16f', 'S12_ADMET.zip': '3329269bd1f3fab7610d3afbe826d8ce9b72642430443ac3593411907f1e197e', 'File_register.csv': '13d0124fb8304fe5b7e0f2b2612229d8400e1e5295b840c44b68169dc378d56d', 'HCC_KPNA2_S1-S12.pdf': 'e07bd7d411adb5008817d72d7d559b88f4c3be7f06d301ab397cdb629c04fcad', 'Start.html': 'f9d0d0cfdd70ee4678d4f74f3653e196dbe8daf8b84f07f752ed00f1590fec0a', 'README.txt': '843af52cc960303dfb31f9f449e760f9690a01768943b69df75c2efb36c37359', 'assemble.py': 'e72c3b181b7f18e488de19db8e1a74e1db3b25d69f649262dcbe44c0ebd900a3'}
chunks = {'parts/S01_Cohorts.zip.part00': 'c20bcd5fcc4b1cebd7dfe1f0bdd24ce725c8ac256c8845fb0f1704ad31f6d30a', 'parts/S01_Cohorts.zip.part01': '3f036984b5fdd60f5c6873814c11faa07cc74ee702553798456486f2755ca06a', 'parts/S01_Cohorts.zip.part02': '197a928bdaed71a4e623282fba5920476fdd27ee133a3fd708ca0b5afaf133ed', 'parts/S02_GEO.zip.part00': '8870010fe1f9140bc499e8518edf6ef4e067dd11c9f2af4b7312a3612b46b379', 'parts/S02_GEO.zip.part01': 'c8655c41c04bf76bdd885a1b4c7335be0a8263d830c6df3dbb9ee60d6be02565', 'parts/S02_GEO.zip.part02': 'b8979b63cf4369c512c0bf980e8bbd38bfe2bed768e0278dc6a4dbeabcc24232', 'parts/S02_GEO.zip.part03': '8e545850625974fa76b3076863d79cc197245361104aca56a18b28e5c55c825a', 'parts/S03_Meta_analysis.zip.part00': '5c601134d278e009b8431c98e96414dc23f32f6764994dad05b7c0d5a81e0794', 'parts/S03_Meta_analysis.zip.part01': '5f70fb0cdaaa715807dbd5a22355e904259172b0255fe049ceb622e62957c0e5', 'parts/S03_Meta_analysis.zip.part02': '25278e445602d99d295a39d8892e93b0f7f623da66f8ce58bd5e2801c11e0331', 'parts/S03_Meta_analysis.zip.part03': '9a46aae68670c64d5f0e271420381c0043597483d9e6ea118f116422e3fcdb4e', 'parts/S03_Meta_analysis.zip.part04': '9520aa4c2bb0e80b188650ba43b857c1dc06d37deff889c95f8992a8c1741a2e', 'parts/S04_Multiomics.zip.part00': 'c143e260733f967828972f692b39bf90b717af3cd5800d52bdd1eb5df9c92468', 'parts/S04_Multiomics.zip.part01': '66507efed2843da69890e82a0a883eefdc0b5f3217d696e9ba348013b53ac83c', 'parts/S04_Multiomics.zip.part02': 'c8ea44d357633e446797336ffecd62c0efb6483b3eb58826777ad2f92acb0695', 'parts/S04_Multiomics.zip.part03': '7929231822f196a0f4870eb448cb7e1baed4311f299c41c7aef02995a182168f', 'parts/S04_Multiomics.zip.part04': 'cbd95e622d8b3ecfeddc69dd40ace55c7e43251db1e406091105d6e93878a5cb', 'parts/S06_External_survival.zip.part00': 'd97380b406575d1f74ef44f0cd36b7b5e782df02338fff621bc3b920790222ec', 'parts/S06_External_survival.zip.part01': '858e26f190d99e9ad1b6e9e6f2a2c347c352362e44c0f5cec0c55f00b539d948', 'parts/S06_External_survival.zip.part02': '1c4341c81d1953d90da10679abbe1d924a4056856cf0d71617df6188eb4e5b2d', 'parts/S06_External_survival.zip.part03': '057c847cb0ebfaeda76d4b1fd02d379501fbc22437f20d71024431a1a50cea95', 'parts/S06_External_survival.zip.part04': '486ca3753baf58de5efb680155fe3652afabecfc6c60e0a9e8c4be817c746d31', 'parts/S06_External_survival.zip.part05': 'e9e0710dc6d13d2af9b6ab79c5d73fda7d8e066eb95bda95a089463594c1f05f', 'parts/S06_External_survival.zip.part06': '4df7b5abb5a2f6eb0200b3d3142540a638bc4cb8b23b6dcfbda4caf2a74e8701', 'parts/S06_External_survival.zip.part07': '6ad284b71f264c7abea547c7e7a2e3c97d473376ffc66a8e7b72c659cdffeed4', 'parts/S06_External_survival.zip.part08': 'b44868e0a6e5f8dbf8787503b04141582d0ab138dc6c05fcd5633396c3937095', 'parts/S06_External_survival.zip.part09': 'fcb7eb027dda07974572a118090e26906540b7f2e0baec18228e8a5ebaca0fae', 'parts/S06_External_survival.zip.part10': 'cdc7313a25fc6ff9cd81d48b123cdaafb0888c37bf630d89a3eccfe27252aaea', 'parts/S08_Enrichment.zip.part00': '8ebc4a6745aa18ac9976bbdaa6944c19346deb2a139ca5f5d613770e3bd1b536', 'parts/S08_Enrichment.zip.part01': 'e4faf15c940deacbbdd92ffe36aff8012efbfc7fbbd81c0f38b1446bfbdd20f8', 'parts/S10_CIBERSORT.zip.part00': '5a0284baf688e1354e28394b6e8cb9e4e4770446496ce3ad408c142b1a8547fc', 'parts/S10_CIBERSORT.zip.part01': '8e2a8475ac0100c025dd08e13e689d725d122e1fda4a8e3e1663be26bd3dbce2', 'parts/S10_CIBERSORT.zip.part02': 'cc8d6ebb4195185dfc7080fe03616fe52bf77b063aa2524d2e534ba9931ef505', 'parts/S10_CIBERSORT.zip.part03': '20d11a22665c7a6f88e7a0495431c8f226e25b2f7d5d0eacc9ec2c4aa1ef2bc6', 'parts/S10_CIBERSORT.zip.part04': '001e454d0f898abd4f49d19d6c8f3c06f56ebdea8f426f1eee5dc5e5c195318b'}
url = 'https://raw.githubusercontent.com/imranzafar-bio/HCC-KPNA2/main/supplementary/'

def fetch(name, signature, online):
    path = root / name
    if path.is_file():
        if digest(path) != signature:
            raise ValueError('Checksum mismatch. Move the altered file before retrying: ' + name)
        return path
    if not online:
        raise FileNotFoundError(name + ' is missing. Use --download to fetch missing files.')
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=root) as temp:
        candidate = Path(temp) / path.name
        print('Downloading', name, flush=True)
        with urllib.request.urlopen(url + name, timeout=180) as src, candidate.open('wb') as dest:
            shutil.copyfileobj(src, dest)
        if digest(candidate) != signature:
            raise ValueError('Download checksum mismatch: ' + name)
        candidate.rename(path)
    return path

def restore(name, online):
    target = root / name
    pieces = [k for k in chunks if k.startswith('parts/' + name + '.part')]
    if not target.exists() and pieces:
        with tempfile.TemporaryDirectory(dir=root) as temp:
            tmp = Path(temp) / name
            with tmp.open('wb') as dest:
                for part in sorted(pieces):
                    with fetch(part, chunks[part], online).open('rb') as source:
                        shutil.copyfileobj(source, dest)
            if digest(tmp) != files[name]:
                raise ValueError('Combined part mismatch: ' + name)
            tmp.rename(target)
    fetch(name, files[name], online)
    print('Verified', name, flush=True)

def main():
    parser = argparse.ArgumentParser(description='Verify and assemble the HCC supplementary files.')
    parser.add_argument('number', nargs='?', type=int, choices=range(1,13), help='One supplement, 1 to 12. Omit to build all.')
    parser.add_argument('--download', action='store_true', help='Fetch missing data from the public GitHub repository.')
    args = parser.parse_args()
    for name in files:
        if args.number is None or name.startswith(f'S{args.number:02d}_'):
            restore(name, args.download)
    if args.number is not None:
        return
    if output.exists():
        if digest(output) == expected:
            print('Verified', output)
            return
        raise FileExistsError(output)
    parts = sorted(root / name for name in files if name.endswith('.zip'))
    if len(parts) != 12:
        raise ValueError('Expected exactly twelve individual ZIPs')
    def add(name):
        date = (2026, 12, 25, 22, 51, 28) if name in ('File_register.csv','Start.html') else (2026, 12, 25, 22, 52, 4)
        info = zipfile.ZipInfo(name, date)
        info.create_system = 3
        info.external_attr = 0o100644 << 16
        compression = zipfile.ZIP_STORED if name.endswith('.pdf') else zipfile.ZIP_DEFLATED
        dest.writestr(info, (root / name).read_bytes(), compress_type=compression, compresslevel=2)
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        path = Path(tmp) / output.name
        with zipfile.ZipFile(path, 'w') as dest:
            for name in ('File_register.csv','HCC_KPNA2_S1-S12.pdf','README.txt'):
                add(name)
            for part in parts:
                with zipfile.ZipFile(part) as source:
                    for item in source.infolist():
                        if item.filename.split('/')[0] != part.stem or '..' in Path(item.filename).parts:
                            raise ValueError(item.filename)
                        dest.writestr(item,source.read(item),compress_type=item.compress_type,compresslevel=2)
            for name in ('Start.html','assemble.py'):
                add(name)
        with zipfile.ZipFile(path) as check:
            if len(check.namelist()) != 401 or check.testzip() is not None:
                raise ValueError('Combined archive integrity check failed')
        path.rename(output)
    print('Created',output)
    print('Original ZIP reproduced exactly' if digest(output)==expected else 'Compression differs. Source archives and combined ZIP integrity verified.')
if __name__ == '__main__':
    main()
