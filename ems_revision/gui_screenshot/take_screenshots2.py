"""Take improved headless screenshots using JS-based interaction."""
import time
from pathlib import Path
from selenium import webdriver
from selenium.webdriver.chrome.options import Options
from selenium.webdriver.common.by import By

OUT = Path(__file__).resolve().parent / 'results'
OUT.mkdir(parents=True, exist_ok=True)
URL = 'http://localhost:8599'


def get_driver():
    opts = Options()
    opts.add_argument('--headless=new')
    opts.add_argument('--window-size=1920,1200')
    opts.add_argument('--disable-gpu')
    opts.add_argument('--force-device-scale-factor=1.5')
    d = webdriver.Chrome(options=opts)
    d.implicitly_wait(8)
    return d


def click_radio(d, label_text):
    """Click a Streamlit radio option by its visible text."""
    d.execute_script(f"""
        const labels = document.querySelectorAll('label');
        for (const lbl of labels) {{
            if (lbl.textContent.trim() === '{label_text}') {{
                lbl.click();
                break;
            }}
        }}
    """)
    time.sleep(2)


def click_button(d, partial_text):
    """Click the first button whose text contains partial_text."""
    d.execute_script(f"""
        const buttons = document.querySelectorAll('button');
        for (const btn of buttons) {{
            if (btn.textContent.includes('{partial_text}')) {{
                btn.click();
                break;
            }}
        }}
    """)


def main():
    d = get_driver()
    try:
        # 1. Demo + Run
        print("[1] Demo Examples with simulation...")
        d.get(URL)
        time.sleep(5)
        click_button(d, 'Run Simulation')
        time.sleep(10)
        d.save_screenshot(str(OUT / 'gui_demo.png'))
        print("   -> gui_demo.png")

        # 2. Playground mode
        print("[2] Playground mode...")
        d.get(URL)
        time.sleep(4)
        click_radio(d, 'Playground')
        time.sleep(3)
        click_button(d, 'Load Example')
        time.sleep(10)
        d.save_screenshot(str(OUT / 'gui_playground.png'))
        print("   -> gui_playground.png")

        # 3. Custom Parameters mode
        print("[3] Custom Parameters mode...")
        d.get(URL)
        time.sleep(4)
        click_radio(d, 'Custom Parameters')
        time.sleep(3)
        d.save_screenshot(str(OUT / 'gui_custom.png'))
        print("   -> gui_custom.png")

    finally:
        d.quit()
    print("[GUI] Done.")


if __name__ == '__main__':
    main()
