"""Take headless Chrome screenshots of the running PyOTIS Streamlit GUI.

Prerequisites:
    - Streamlit must be running on http://localhost:8599
    - selenium + Chrome must be available

Produces:
    results/gui_demo.png      - Demo Examples mode after running App 1
    results/gui_playground.png - Playground mode (BTC tab)
"""
from __future__ import annotations

import time
from pathlib import Path

from selenium import webdriver
from selenium.webdriver.chrome.options import Options
from selenium.webdriver.common.by import By
from selenium.webdriver.support.ui import WebDriverWait
from selenium.webdriver.support import expected_conditions as EC

HERE = Path(__file__).resolve().parent
OUT  = HERE / 'results'
OUT.mkdir(parents=True, exist_ok=True)

URL = 'http://localhost:8599'


def get_driver():
    opts = Options()
    opts.add_argument('--headless=new')
    opts.add_argument('--window-size=1920,1200')
    opts.add_argument('--disable-gpu')
    opts.add_argument('--force-device-scale-factor=1.5')
    d = webdriver.Chrome(options=opts)
    d.implicitly_wait(10)
    return d


def screenshot_demo(d: webdriver.Chrome):
    """Navigate to Demo Examples mode, run App 1, screenshot."""
    d.get(URL)
    time.sleep(5)

    # Click "Run Simulation" button
    try:
        buttons = d.find_elements(By.XPATH, "//button")
        for btn in buttons:
            if 'Run' in btn.text:
                btn.click()
                break
        time.sleep(8)  # wait for simulation to complete
    except Exception as e:
        print(f"  WARN: could not click Run: {e}")
        time.sleep(3)

    # Full page screenshot
    d.save_screenshot(str(OUT / 'gui_demo.png'))
    print(f"  Saved: {OUT / 'gui_demo.png'}")


def screenshot_playground(d: webdriver.Chrome):
    """Switch to Playground mode, load example, screenshot."""
    d.get(URL)
    time.sleep(4)

    # Click Playground radio in sidebar
    try:
        labels = d.find_elements(By.XPATH,
            "//div[@data-testid='stSidebar']//label")
        for lbl in labels:
            if 'Playground' in lbl.text:
                lbl.click()
                break
        time.sleep(3)

        # Click "Load Example" button
        buttons = d.find_elements(By.XPATH, "//button")
        for btn in buttons:
            if 'Load' in btn.text:
                btn.click()
                break
        time.sleep(8)
    except Exception as e:
        print(f"  WARN: could not navigate to Playground: {e}")
        time.sleep(3)

    d.save_screenshot(str(OUT / 'gui_playground.png'))
    print(f"  Saved: {OUT / 'gui_playground.png'}")


def screenshot_custom(d: webdriver.Chrome):
    """Switch to Custom Parameters mode, screenshot."""
    d.get(URL)
    time.sleep(4)

    try:
        labels = d.find_elements(By.XPATH,
            "//div[@data-testid='stSidebar']//label")
        for lbl in labels:
            if 'Custom' in lbl.text:
                lbl.click()
                break
        time.sleep(3)
    except Exception as e:
        print(f"  WARN: could not navigate to Custom: {e}")

    d.save_screenshot(str(OUT / 'gui_custom.png'))
    print(f"  Saved: {OUT / 'gui_custom.png'}")


def main():
    d = get_driver()
    try:
        print("[GUI] Taking Demo Examples screenshot...")
        screenshot_demo(d)
        print("[GUI] Taking Playground screenshot...")
        screenshot_playground(d)
        print("[GUI] Taking Custom Parameters screenshot...")
        screenshot_custom(d)
    finally:
        d.quit()
    print("[GUI] Done.")


if __name__ == '__main__':
    main()
